from ..core import nddata
from ..general_functions import strm, lsafen, read_binary
from ..datadir import rclone_search, log_fname
import numpy as np
from numpy import r_
import re
from io import StringIO
import os
import logging
import types
import numbers

logger = logging.getLogger("pyspecdata.load_files.bruker_esr")
b0_texstr = r"$B_0$"


def _collapse_string_lists(val):
    flattened = []
    for item in val:
        if (
            isinstance(item, list)
            or isinstance(item, tuple)
            and not all(
                [j == "REAL" or j == "CPLX" or j == "IMAG" for j in val]
            )
        ):
            print("recursing with", item)
            flattened.append(_collapse_string_lists(item))
        elif isinstance(item, numbers.Number):
            flattened.append(str(item))
        elif isinstance(item, str):
            flattened.append(item)
        else:
            raise TypeError("type of", type(item), "not understood")
    return " ".join(flattened)


def resolve_missing_xepr_companion(companion, exp_type, zenodo):
    """Find or download an XEPR companion file.

    Parameters
    ----------
    companion : str
        Path to the missing XEPR companion file.
    exp_type : str
        Experiment type used to determine where remote data should be stored.
    zenodo : str or None
        Deposition number on Zenodo.  If provided, download the companion file
        from this deposition.  Otherwise, search configured rclone remotes.

    Returns
    -------
    str
        Path to the resolved companion file.
    """
    if exp_type is None:
        raise ValueError(
            "I could probably find "
            "your file remotely, but you called with "
            "exp_type None!"
        )
    if zenodo is not None:
        from .zenodo import zenodo_download

        return zenodo_download(
            zenodo,
            rf"^{re.escape(os.path.basename(companion))}$",
            exp_type=exp_type,
        )
    rclone_search(
        os.path.split(companion)[-1],
        exp_type,
        os.path.split(companion)[0],
    )
    return companion


def xepr(
    filename,
    exp_type=None,
    dimname="",
    zenodo=None,
):
    """For opening Xepr files.

    Parameters
    ----------
    filename : str
        The filename that ends with ``.DSC``, ``.DTA``, or ``.YGF``.
    zenodo : str, optional
        Deposition number on Zenodo.  If a required companion file is not
        present locally, download it from this deposition instead of searching
        rclone remotes.
    """

    # {{{ determine the pair of filenames that we need
    filename = (
        filename[:-4] + filename[-4:].upper()
    )  # case insensitive extension
    if filename[-4:] == ".DTA":
        filename_spc, filename_par = filename, filename.replace(".DTA", ".DSC")
    elif filename[-4:] == ".DSC":
        filename_spc, filename_par = filename.replace(".DSC", ".DTA"), filename
    elif filename[-4:] == ".YGF":
        filename_spc, filename_par = filename.replace(
            ".YGF", ".DTA"
        ), filename.replace(".YGF", ".DSC")
    else:
        raise ValueError(
            strm(
                "When guessing that the filename is a"
                " WinEPR file, the extension must be either .SPC or"
                " .PAR\n"
                "This one is called",
                repr(filename),
            )
        )
    # {{{ check if the extension is upper or lowercase
    orig_spc = filename_spc
    if not os.path.exists(filename_spc):
        logging.debug(f"{filename_spc} doesn't exist -- trying lowercase")
        filename_spc = filename_spc[:-4] + filename_spc[-4:].lower()
    if not os.path.exists(filename_spc):
        filename_spc = orig_spc
    orig_par = filename_par
    if not os.path.exists(filename_par):
        logging.debug(f"{filename_par} doesn't exist -- trying lowercase")
        filename_par = filename_par[:-4] + filename_par[-4:].lower()
    if not os.path.exists(filename_par):
        filename_par = orig_par
    # }}}
    # }}}
    # {{{ load the parameters
    v = xepr_load_acqu(filename_par)
    # {{{ flatten the dictionary (remove the uppermost/block
    #     level)
    new_v = {}
    for k_a, v_a in v.items():
        new_v.update(v_a)
    v = new_v
    # }}}
    ikkf = v["IKKF"]
    if type(ikkf) is str:
        ikkf = [ikkf]

    # }}}
    # {{{ load the data
    if not os.path.exists(filename_spc):
        filename_spc = resolve_missing_xepr_companion(
            filename_spc, exp_type, zenodo
        )
    with open(filename_spc, "rb") as fp:
        if all([j == "REAL" for j in ikkf]):
            data = read_binary(fp, ">f8")
        elif all([j == "CPLX" for j in ikkf]):
            data = read_binary(fp, ">c16")
        else:
            raise ValueError(
                "the data type (IKKF) is givn as "
                + " ".join(ikkf)
                + " and I don't support mixed types!"
            )
    # }}}
    # {{{ use the parameters to determine the axes
    #     pop parameters that are just part of the axes
    x_points = v.pop("XPTS")
    x_axis = r_[0:x_points]
    # the following is NOT the same as *=, which preserves the
    # type (=bad!)!!!
    x_axis = x_axis * v.pop("XWID") / x_axis[-1]  # wouldn't be a huge
    #         difference, but I'm not sure if this is correct
    #         (I think so)
    x_axis += v.pop(
        "XMIN"
    )  # actually using pop is better than calling these, so that we don't have
    #    redundant information
    harmonics = np.array(
        [[False] * 2] * 5
    )  # inner dimension for the 90 degree phase
    for j, jval in enumerate(["1st", "2nd", "3rd", "4th", "5th"]):
        for k, kval in enumerate(["", "90"]):
            thiskey = "Enable" + jval + "Harm" + kval
            if thiskey in v.keys() and v[thiskey]:
                harmonics[j, k] = True
    n_harmonics = np.sum(harmonics)
    if n_harmonics == 0:
        n_harmonics = 1
    logger.debug("there are %d harmonics" % n_harmonics)
    if n_harmonics > 1:
        logger.debug(
            "there are %d harmonics, first is of type %s"
            % (n_harmonics, ikkf[0])
        )
    # }}}
    # {{{ fix redundant naming
    if (
        "YNAM" in v.keys()
        and "XNAM" in v.keys()
        and v["YNAM"] == v["XNAM"] == "Time"
    ):
        v["YNAM"] = "t1"
        v["XNAM"] = "t2"
    # }}}
    # {{{ check that calculated axes match dimensions
    y_points_calcd = len(data) // x_points // n_harmonics
    if "XNAM" in list(v.keys()):
        x_dimname = v["XNAM"]
    else:
        x_dimname = b0_texstr
    dimname_list = [x_dimname]
    dimsize_list = [x_points]
    dims_accounted_for = {x_dimname}
    dims_to_label = {x_dimname: x_axis}

    def interpret_units(un_key):
        retval = v.pop(un_key)
        if retval[0] == "'":
            retval = retval.replace("'", "")
        return retval

    if "XUNI" in list(v.keys()):
        dim_units = {x_dimname: interpret_units("XUNI")}
    else:
        dim_units = {}
    if n_harmonics > 1:
        dimname_list = dimname_list + ["harmonic"]
        dimsize_list = dimsize_list + [n_harmonics]
        # {{{ generate a grid of labels and mask out the ones we want
        # harmonic_axes = np.array([[(1,0),(2,0),(3,0),(4,0),(5,0)],
        #    [(1,90),(2,90),(3,90),(4,90),(5,90)]],
        #    dtype=[('harmonic','int'),('phase','int')])
        harmonic_axes = np.array(
            [
                (1, 0),
                (2, 0),
                (3, 0),
                (4, 0),
                (5, 0),
                (1, 90),
                (2, 90),
                (3, 90),
                (4, 90),
                (5, 90),
            ],
            dtype=[("harmonic", "int"), ("phase", "int")],
        )
        harmonic_axes = harmonic_axes.reshape(2, 5).T
        harmonic_axes = harmonic_axes[harmonics]
        dims_to_label.update({"harmonic": harmonic_axes})
        logger.debug(
            "I found multiple harmonics, and am loading them into the"
            " 'harmonics' axis.  This is experimental.  You most likely will"
            " want to select the 0th element of the harmonic axis."
        )
        dims_accounted_for |= {"harmonic"}
        # }}}
    y_dim_name = None
    if y_points_calcd > 1:
        if "YPTS" in list(v.keys()):
            assert v["YPTS"] == y_points_calcd, (
                "y points left over after"
                " reshaping according to harmonics (y_points_calcd="
                + str(y_points_calcd)
                + ") doesn't match the number of data points"
            )
            assert "YTYP" in list(v.keys()), (
                "No parameter YTYP -- how do you expect me to know the type of"
                " 2D dataset??"
            )
            if v["YTYP"] == "IGD":
                logger.debug("Found YTYP=IGD, assuming this is a power series")
                assert "YNAM" in list(v.keys()), (
                    "No parameter YNAM -- how do you expect me to know the"
                    " name of the second dimension??"
                )
                y_dim_name = v.pop("YNAM")
                if isinstance(y_dim_name, list):
                    y_dim_name = " ".join(
                        y_dim_name
                    )  # it gets split into a list, which for XEpr files
                    #    shouldn't be happening, but fix later
                    if y_dim_name[0] == "'":
                        y_dim_name = y_dim_name.replace("'", "")
                if y_dim_name.startswith("'") and y_dim_name.endswith("'"):
                    y_dim_name = y_dim_name[1:-1]
                assert "YUNI" in list(v.keys()), (
                    "No parameter YUNI -- how do you expect me to know the"
                    " units of the second dimension??"
                )
                dim_units.update({y_dim_name: interpret_units("YUNI")})
                filename_ygf = filename_par[:-4] + ".YGF"
                for j in range(2):
                    if not os.path.exists(filename_ygf) and j > 0:
                        filename_ygf = (
                            filename_ygf[:-4] + filename_ygf[-4:].lower()
                        )
                    if not os.path.exists(filename_ygf):
                        filename_ygf = resolve_missing_xepr_companion(
                            filename_ygf, exp_type, zenodo
                        )
                with open(filename_ygf, "rb") as fp:
                    y_axis = read_binary(fp, ">f8", count=y_points_calcd)
                log_fname(
                    *(
                        ("data_files",)
                        + tuple(
                            os.path.split(os.path.normpath(filename_ygf))[::-1]
                        )
                        + (exp_type,)
                    )
                )
                assert (
                    len(y_axis) == y_points_calcd
                ), "Length of the power axis doesn't seem to match!"
            elif v["YTYP"] == "IDX":
                temp = v.pop("YMIN")
                y_axis = np.linspace(temp, temp + v.pop("YWID"), v.pop("YPTS"))
                y_dim_name = v.pop("YNAM")
                assert (
                    len(y_axis) == y_points_calcd
                ), "Length of the y axis doesn't seem to match!"
            else:
                raise ValueError(
                    strm(
                        "found YTYP=",
                        v["YTYP"],
                        " which is not currently programmed",
                    )
                )
        else:
            logger.debug(
                "y_points_calcd is greater than 1, but YPTS is not set, so"
                " assuming WinEPR style"
            )
            assert y_points_calcd == v["REY"], (
                "Trying WinEPR style and I thought REY was the indirect dim,"
                " guess not"
            )
            if dimname == "":
                y_dim_name = v["JEY"]
            dimsize_list = [y_points_calcd] + dimsize_list
            y_axis = r_[0 : v["REY"]]
            y_axis *= v["MPS"]
            y_axis += v["XYLB"]  # the starting attenuation
            y_axis = 10 ** (-y_axis / 10.0)  # convert to linear power
            y_axis *= v["MP"] / y_axis[0]  # the initial power
            y_axis *= 1e-3  # convert from mW to W
        dimsize_list = [y_points_calcd] + dimsize_list
        dimname_list = [y_dim_name] + dimname_list
        dims_accounted_for |= {y_dim_name}
        dims_to_label.update({y_dim_name: y_axis})
    data = nddata(data, dimsize_list, dimname_list)
    extra_dims = set(data.dimlabels) - dims_accounted_for
    assert len(extra_dims) == 0, strm(
        "You seem to have one or more extra dimension(s)called",
        str(extra_dims),
        "(Code below is just copied from winepr -- need to update)",
    )
    data.labels(dims_to_label)
    for k, val in dim_units.items():
        data.set_units(k, val)
    # }}}
    data.other_info.update(v)
    data.reorder(x_dimname)
    if "Microwave Power" in data.dimlabels:
        # convert from W to dBm
        data.set_axis("Microwave Power", lambda x: 10 * np.log10(x)).set_units(
            "Microwave Power", "dBm"
        )
    if data.get_units(x_dimname) == "s":
        data.rename(x_dimname, "t")
    # {{{ this is a hack -- should be replaced with pint, etc, but needs
    # more thought for a general solution!
    for thisdim in data.dimlabels:
        if data.get_units(thisdim) == "ns":
            data[thisdim] /= 1e9
            data.set_units(thisdim, "s")
    if "Field" in data.dimlabels:
        data.rename("Field", b0_texstr)
    # }}}
    # {{{ add pulsspel functions
    if "PlsSPELPrgTxt" in data.get_prop():

        def find_phcyc(d):
            "PulseSPEL allows many phase cycle lists in the exp file, with"
            "only one selected.  Show the selected one."
            pattern = (
                r'begin +(lists\d*) +"'
                + re.escape(d.get_prop("PlsSPELLISTSlct"))
                + r'"(.*?)end \1'
            )
            match = re.search(
                pattern, d.get_prop("PlsSPELPrgTxt"), flags=re.DOTALL
            )
            if match:
                return match.group(0)  # full block including begin/end
            else:
                raise ValueError("couldn't find phcyc")

        if type(data.get_prop("PlsSPELLISTSlct")) in [tuple, list]:
            data.set_prop(
                "PlsSPELLISTSlct",
                _collapse_string_lists(data.get_prop("PlsSPELLISTSlct")),
            )
        if type(data.get_prop("PlsSPELEXPSlct")) in [tuple, list]:
            data.set_prop(
                "PlsSPELEXPSlct",
                _collapse_string_lists(data.get_prop("PlsSPELEXPSlct")),
            )
        data.find_phcyc = types.MethodType(find_phcyc, data)

        def find_ppg(d):
            "PulseSPEL allows many pulse programs in the exp file, with only"
            "one selected.  Show the selected one."
            pattern = (
                r'begin +(exp\d*) +"'
                + d.get_prop("PlsSPELEXPSlct")
                + r'"(.*?)end \1'
            )
            match = re.search(
                pattern, d.get_prop("PlsSPELPrgTxt"), flags=re.DOTALL
            )
            if match:
                return match.group(0)  # full block including begin/end
            else:
                raise ValueError(
                    d.get_prop("PlsSPELPrgTxt")
                    + "\n\n"
                    + "couldn't find ppg with pattern: "
                    + pattern
                    + "in above"
                )

        data.find_ppg = types.MethodType(find_ppg, data)
    # }}}
    return data


def winepr(filename, dimname="", exp_type=None):
    """For opening WinEPR files.

    Parameters
    ----------
    filename : str
        The filename that ends with either ``.par`` or ``.spc``.
    """
    # {{{ determine the pair of filenames that we need
    filename = (
        filename[:-4] + filename[-4:].upper()
    )  # case insensitive extension
    if filename[-4:] == ".SPC":
        filename_spc, filename_par = filename, filename.replace(".SPC", ".PAR")
    elif filename[-4:] == ".PAR":
        filename_spc, filename_par = filename.replace(".PAR", ".SPC"), filename
    else:
        raise ValueError(
            strm(
                "When guessing that the filename is a"
                " WinEPR file, the extension must be either .SPC or"
                " .PAR\n"
                "This one is called",
                repr(filename),
            )
        )
    # {{{ check if the extension is upper or lowercase
    if not os.path.exists(filename_spc):
        filename_spc = filename_spc[:-4] + filename_spc[-4:].lower()
        filename_par = filename_par[:-4] + filename_par[-4:].lower()
    # }}}
    # }}}
    # {{{ load the data
    if not os.path.exists(filename_spc):
        if exp_type is None:
            raise ValueError(
                "I could probably find "
                "your file remotely, but you called with "
                "exp_type None!"
            )
        rclone_search(
            os.path.split(filename_spc)[0],
            exp_type,
            os.path.split(filename_spc)[-1],
        )
    with open(filename_spc, "rb") as fp:
        data = read_binary(fp, "<f4")
    # }}}
    # load the parameters
    v = winepr_load_acqu(filename_par)
    # {{{ use the parameters to determine the axes
    xpoints = v["RES"]
    ypoints = len(data) // xpoints
    if ypoints > 1:
        if ypoints != v["REY"]:
            raise RuntimeError("I thought REY was the indirect dim, guess not")
        if dimname == "":
            dimname = v["JEY"]
        data = nddata(data, [ypoints, xpoints], [dimname, b0_texstr])
    else:
        data = nddata(data, [xpoints], [b0_texstr])
    xlabels = np.linspace(
        v["HCF"] - v["HSW"] / 2.0, v["HCF"] + v["HSW"] / 2.0, xpoints
    )
    if len(data.dimlabels) > 1:
        yaxis = r_[0 : v["REY"]]
        if dimname == "mw-power-sweep":
            yaxis *= v["MPS"]
            yaxis += v["XYLB"]  # the starting attenuation
            yaxis = 10 ** (-yaxis / 10.0)  # convert to linear power
            yaxis *= v["MP"] / yaxis[0]  # the initial power
            yaxis *= 1e-3  # convert from mW to W
            data.rename("mw-power-sweep", "power")
            dimname = "power"
        data.labels([dimname, b0_texstr], [yaxis, xlabels])
        data.reorder([b0_texstr, dimname])
    else:
        data.labels([b0_texstr], [xlabels])
    data.set_units(b0_texstr, v.get("XXUN", "G"))
    # }}}
    # {{{ use the parameters to rescale the data
    rg = v["RRG"]
    data /= rg
    # could also use RMA = modulation
    try:
        data /= v["JNS"]  # divide by number of scans
    except Exception:
        pass
    # data /= v['MP'] # divide by power <-- weird, don't do this!
    # }}}
    data.other_info.update(v)
    return data


# SINGLE_USE_EXCEPTION
def winepr_load_acqu(filename):
    "Load the parameters for the winepr filename"
    # text mode uses universal newlines, which handles the CR-only
    # terminators that E-scan/WinEPR writes
    with open(filename, "r") as fp:
        lines = fp.readlines()
    # some keys (e.g. XYUN) have an empty value
    line_re = re.compile(r"([_A-Za-z0-9]+) *(.*)")
    lines = list(map(lambda x: x.rstrip(), lines))
    # lines = [j.rstrip('\n') for j in lines] # because it's just \n, even on
    # windows
    v = {"DRS": 4096, "RES": 1024, "HSW": 50}
    for line in lines:
        m = line_re.match(line)
        if m is None:
            raise RuntimeError(
                "Warning:",
                lsafen(repr(line)),
                "does not appear to be a valid WinEPR format line, and I"
                " suspect this is a problem with the terminators!",
            )
        else:
            name = m.groups()[0]
            value = m.groups()[1]
            try:
                value = int(value)
            except Exception:
                try:
                    value = np.double(value)
                except Exception:
                    pass
            v[name] = value
    jss = int(v["JSS"])
    parameters = [
        "DUAL",
        "2D",
        "FT",
        "MAN0",
        "MAN1",
        "PROT",
        "VEPR",
        "POW",
        "ABS",
        "FTX",
        "FTY",
        "POW2",
        "ABS2",
    ]
    parameters = list(map((lambda x: "s_" + x), parameters))
    masks = [
        0x00000001,
        0x00000002,
        0x00000004,
        0x00000008,
        0x00000010,
        0x00000020,
        0x00000040,
        0x00000080,
        0x00000100,
        0x00000200,
        0x00000400,
        0x00000800,
        0x00001000,
    ]
    values = list(map((lambda x: x & jss), masks))
    values = list(map(bool, values))
    values = list(map(bool, values))
    v.update(dict(list(zip(parameters, values))))
    return v


# SINGLE_USE_EXCEPTION
def xepr_load_acqu(filename):
    """Load the Xepr acquisition parameter file, which should be a .dsc
    extension.

    Returns
    -------
    A dictionary of the relevant results.
    Because of the format of the .dsc files, this is a dictionary of
    dictionaries, where the top-level keys are the hash-block (*i.e.*
    ``#DESC``, *etc.*).
    """

    def auto_string_convert(x):
        """genfromtxt is from numpy -- with dtype=None, it does
        automatic type conversion -- note that strings with
        spaces will be returned as a record array it appears to
        need this StringIO function rather than a string because
        it's designed to read directly from a file.  The tolist
        converts the record array to a list."""
        if len(x):
            try:
                result = np.genfromtxt(
                    StringIO(x), dtype=None, encoding="utf-8"
                ).tolist()
            except Exception:
                raise ValueError("genfromtxt chokes on " + repr(x))
            if type(result) is str and result[0] == "'" and result[-1] == "'":
                result = result[1:-1]
            return result
        else:
            return None

    def replace_escaped_newlines(val):
        if isinstance(val, str):
            val = val.replace("\\n", "\n")
            val = val.replace("\n\\", "\n")
            if val and val[0] == "'" and val[-1] == "'":
                val = val[1:-1]
            return val
        if isinstance(val, list):
            return [replace_escaped_newlines(v) for v in val]
        return val

    which_block = None
    block_re = re.compile(r"^ *#(\w+)")
    comment_re = re.compile(r"^ *\*")
    variable_re = re.compile(r"^ *([^\s]*)\s+(.*?) *$", re.DOTALL)
    comma_re = re.compile(r"\s*,\s*")
    block_list = None  # to clarify this is unset to start
    lookahead_line = None
    prev_line = None
    with open(filename, "r", encoding="utf-8") as fp:
        blocks = {}
        # {{{ read lines and assign to the appropriate block
        continued = False
        while True:
            if continued is True:
                line = lookahead_line
            else:
                try:
                    line = next(fp)
                except StopIteration:
                    break
            line = line.rstrip("\n")
            continued = False
            while line.rstrip().endswith("\\"):
                # for some reason, \r all over the place
                line = line.rstrip()[:-1]
                if continued is True:
                    continuation = lookahead_line
                else:
                    continuation = next(fp)
                # {{{ deal with an error in how the files are stored --
                #     sometimes we get a real \n and a \\n
                try:
                    lookahead_line = next(fp)
                except StopIteration:
                    lookahead_line = ""
                if lookahead_line:
                    if (
                        lookahead_line.startswith("\\n")
                        or lookahead_line.strip() == ""
                        and not continuation.endswith("\\")
                    ):
                        continuation += "\\"
                    elif line.startswith(
                        "PlsSPELPrgTxt"
                    ) and not continuation.startswith("PlsSPELShpTxt"):
                        continuation += "\\"
                # }}}
                if continuation == "":
                    print("broke on empty")
                    break
                line += continuation.rstrip("\n")
                continued = True
            m = comment_re.search(line)
            if m:
                pass
            else:
                m = block_re.search(line)
                if m:
                    if which_block is not None:
                        blocks.update({which_block: dict(block_list)})
                    which_block = m.groups()[0]
                    block_list = []
                else:
                    if which_block is None:
                        raise ValueError(
                            "Appears to be stuff outside the first hashed"
                            " block which, as far as I know, should not be"
                            " allowed.  The first non-comment line I see is: "
                            + repr(line)
                        )
                    else:
                        m = variable_re.search(line)
                        if m:
                            raw_val = m.groups()[1]
                            if continued:
                                value = replace_escaped_newlines(raw_val)
                                block_list.append((m.groups()[0], value))
                            elif "," in raw_val and "\\n" not in raw_val:
                                # {{{ break into lists
                                values = list(
                                    map(
                                        auto_string_convert,
                                        comma_re.split(raw_val),
                                    )
                                )
                                values = [
                                    replace_escaped_newlines(v) for v in values
                                ]
                                if isinstance(value, list):
                                    values = _collapse_string_lists(values)
                                block_list.append((m.groups()[0], values))
                                # }}}
                            else:
                                value = auto_string_convert(raw_val)
                                value = replace_escaped_newlines(value)
                                if isinstance(value, list):
                                    value = _collapse_string_lists(value)
                                block_list.append((m.groups()[0], value))
                        elif line == "":
                            continue
                        else:
                            raise ValueError(
                                "I don't know what to do with the line:\n"
                                + line
                                + "previous was:\n"
                                + prev_line
                            )
            prev_line = line
        blocks.update({which_block: dict(block_list)})
        # }}}
    return blocks
