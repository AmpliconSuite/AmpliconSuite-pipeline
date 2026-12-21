"""AmpliconClassifier options that AmpliconSuite-pipeline passes through.

Both entry points (AmpliconSuite-pipeline.py and GroupedAnalysisAmpSuite.py) and the container wrappers accept
--AC_config, --no_known_false_filter and --bfb_solver. They are added to the AC command only when the user sets
them, so AC's own defaults apply otherwise. These flags need AmpliconClassifier 2.1.0 or newer.
"""

import os

BFB_SOLVER_CHOICES = ["auto", "gurobi", "mosek", "cbc"]

# PAA flag -> the AC flag it becomes.
AC_FLAG_NAMES = {
    "AC_config": "--config",
    "no_known_false_filter": "--no_known_false_filter",
    "bfb_solver": "--bfb_solver",
}

# AC's known false lists: reference -> list file reference (from AC's ampclasslib/known_false_filter.py).
KNOWN_FALSE_LIST_REFS = {"GRCh38": "GRCh38", "GRCh38_viral": "GRCh38", "hg19": "GRCh37", "GRCh37": "GRCh37"}


class ACOptionError(Exception):
    pass


def add_ac_arguments(parser):
    """Add the AC passthrough flags to an argparse parser."""
    parser.add_argument("--AC_config", metavar='FILE', help="AmpliconClassifier parameter configuration file (JSON), "
                        "passed to AC as --config. Requires AC 2.1.0 or newer.")
    parser.add_argument("--no_known_false_filter", help="Keep features that match AmpliconClassifier's list of known "
                        "false amplicons (germline CNVs and reference problems). AC removes them by default. Requires "
                        "AC 2.1.0 or newer.", action='store_true', default=False)
    parser.add_argument("--bfb_solver", metavar='STR', help="ILP solver for BFBArchitect within AmpliconClassifier: "
                        "'auto' (AC's default) picks Gurobi if a license can be checked out, otherwise MOSEK, "
                        "otherwise CBC. Requires AC 2.1.0 or newer.", choices=BFB_SOLVER_CHOICES, default=None)


def requested_ac_options(args):
    """Return the passthrough options the user set, as {paa_flag: value}."""
    requested = {}
    if getattr(args, "AC_config", None):
        requested["AC_config"] = args.AC_config
    if getattr(args, "no_known_false_filter", False):
        requested["no_known_false_filter"] = True
    if getattr(args, "bfb_solver", None):
        requested["bfb_solver"] = args.bfb_solver
    return requested


def validate_ac_config_path(args):
    """Make --AC_config absolute and check that it exists. Raises ACOptionError."""
    path = getattr(args, "AC_config", None)
    if not path:
        return
    path = os.path.realpath(path)
    if not os.path.isfile(path):
        raise ACOptionError("--AC_config file not found: {}".format(path))
    args.AC_config = path


def ac_option_args(requested, help_output):
    """Return the AC command-line arguments for the requested options.

    help_output is the text of `amplicon_classifier.py --help`. Raises ACOptionError naming every requested flag
    that the installed AC does not have.
    """
    missing = [AC_FLAG_NAMES[k] for k in requested if AC_FLAG_NAMES[k] not in help_output]
    if missing:
        paa_flags = ["--" + k for k in requested if AC_FLAG_NAMES[k] in missing]
        raise ACOptionError("The installed AmpliconClassifier does not support {} (needed for {}). "
                            "Install AmpliconClassifier 2.1.0 or newer, or leave these options out.".format(
                                ", ".join(missing), ", ".join(paa_flags)))

    ac_args = []
    if "AC_config" in requested:
        ac_args += ["--config", requested["AC_config"]]
    if "no_known_false_filter" in requested:
        ac_args.append("--no_known_false_filter")
    if "bfb_solver" in requested:
        ac_args += ["--bfb_solver", requested["bfb_solver"]]
    return ac_args


def known_false_list(ac_src, ref, filter_disabled):
    """Describe the known false list AC applies for ref, e.g. 'GRCh38 1.2', 'off' or 'NA'.

    'off': the user passed --no_known_false_filter. 'NA': AC has no list for this reference, or the installed
    AC has no known false filter (older than 2.1.0).
    """
    if filter_disabled:
        return "off"
    list_ref = KNOWN_FALSE_LIST_REFS.get(ref)
    if not list_ref or not ac_src:
        return "NA"
    path = os.path.join(ac_src, "ampclasslib", "resources", "known_false_events_{}.tsv".format(list_ref))
    try:
        with open(path) as infile:
            for line in infile:
                if not line.startswith("#"):
                    break
                fields = line[1:].rstrip("\n").split("\t")
                if len(fields) >= 2 and fields[0].strip() == "list_version":
                    return "{} {}".format(list_ref, fields[1].strip())
    except (IOError, OSError):
        return "NA"
    return "NA"


def ac_metadata(requested, ac_src, ref):
    """Run metadata fields for the AC options and the known false list."""
    return {
        "AC_config_file": requested.get("AC_config", "NA"),
        "AC_bfb_solver": requested.get("bfb_solver", "auto"),
        "AC_known_false_list": known_false_list(ac_src, ref, "no_known_false_filter" in requested),
    }


CONTAINER_AC_CONFIG_DIR = "/home/ac_config/"


def container_ac_options(args):
    """For the container wrappers: the PAA argstring fragment and the read-only mount for the AC options.

    Returns (argstring, mount), where mount is None or (host_path, container_path). Raises ACOptionError if
    --AC_config names a missing file.
    """
    validate_ac_config_path(args)
    argstring = ""
    mount = None
    if getattr(args, "AC_config", None):
        container_path = CONTAINER_AC_CONFIG_DIR + os.path.basename(args.AC_config)
        mount = (args.AC_config, container_path)
        argstring += " --AC_config " + container_path
    if getattr(args, "no_known_false_filter", False):
        argstring += " --no_known_false_filter"
    if getattr(args, "bfb_solver", None):
        argstring += " --bfb_solver " + args.bfb_solver
    return argstring, mount
