"""Command-line interface for polnet.

:func:`app` is the entry point registered as ``polnet`` in
pyproject.toml. It parses the arguments and dispatches to one of
three subcommands: ``simulate`` (sample stage), ``render`` (render
stage) and ``run`` (both).

Usage::

    polnet simulate config/all_features.yaml            # sample stage only
    polnet simulate config/all_features.yaml -v -s 42 -n 5
    polnet simulate config/all_features.yaml --export-csv

    polnet render config/all_features.yaml               # render every TomoNNN
    polnet render config/all_features.yaml --tomo 2       # render only Tomo002
    polnet render config/all_features.yaml --v-size 4 --outputs density,labels
    polnet render config/all_features.yaml --device cpu

    polnet run config/all_features.yaml                   # simulate + render
    polnet run config/all_features.yaml -s 42 -n 5

``polnet -h`` lists the arguments of every subcommand;
``polnet <command> -h`` lists those of one.
"""

import argparse
import logging
from pathlib import Path
import shutil
import sys

import yaml

from . import __version__
from .config_keys import warn_unknown_yaml_keys
from .logging_conf import (
    _LOGGER as logger,
    setup_logger,
)
from .pipeline import check_render, gen_tomos, render_tomos, stale_renders


def app(argv: list[str] | None = None) -> int:
    """Parse the arguments and run the requested subcommand.

    Args:
        argv (list[str] | None): The CLI arguments without the program
            name; ``None`` (the entry-point call) reads ``sys.argv[1:]``.

    Returns:
        int: The exit status. ``0`` on success. ``1``, with a message on
        stderr, when the configuration file does not exist, is not valid
        YAML (the message gives the line and the column), is empty or is
        not a mapping of sections, or lacks ``folders.output`` or a
        section its subcommand requires (``simulate``: ``folders``,
        ``global``, ``sample``; ``render``: ``folders``, ``render``;
        ``run``: the four), or holds one of them that is not a mapping
        (for ``render`` also a ``global`` section that is not one);
        and ``1`` when the pipeline raises an ``Exception``, which is
        logged as an error with its traceback at debug level.

    Raises:
        SystemExit: With code 2 on a usage error, after argparse prints
            the usage line and the error to stderr; with code 0 after
            ``-h``/``--help`` or ``--version``.
        OSError: If the configuration path is a directory, or if the
            output directory cannot be created, as when its path is an
            existing file.
    """
    if argv is None:
        argv = sys.argv[1:]

    parser = _build_parser()
    args = parser.parse_args(argv)
    return args.handler(args, argv)


def _build_parser() -> argparse.ArgumentParser:
    """Build the ``polnet`` parser: top level + three subparsers.

    The top-level usage line spells out the full command form, so a
    usage error shows it, and the top-level help ends
    with :func:`_arguments_overview`.

    Returns:
        argparse.ArgumentParser: The parser, with ``simulate``,
        ``render`` and ``run`` subcommands wired to their handlers via
        ``set_defaults``.
    """
    parser = argparse.ArgumentParser(
        prog="polnet",
        usage="%(prog)s [-h] [--version] {simulate,render,run} "
        "config [options]",
        description="PolNet: a comprehensive tool for generating "
        "synthetic cryo-electron tomograms.",
        epilog=_arguments_overview(),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    parent = argparse.ArgumentParser(add_help=False)
    _add_common_args(parent)

    # prog is given explicitly: by default argparse derives it from
    # the top-level usage, which here is the hand-written full form.
    subparsers = parser.add_subparsers(
        dest="command", required=True, title="commands", prog="polnet"
    )

    simulate = subparsers.add_parser(
        "simulate",
        parents=[parent],
        help="Run the sample stage only (membranes, filaments, proteins).",
    )
    _add_simulate_args(simulate)
    simulate.set_defaults(handler=_run_simulate)

    render = subparsers.add_parser(
        "render",
        parents=[parent],
        help="Render a simulated sample's TomoNNN directories into "
        "density/labels/instances/micrograph/reconstruction volumes.",
    )
    _add_tomo_arg(render)
    _add_render_args(render)
    render.set_defaults(handler=_run_render)

    run = subparsers.add_parser(
        "run",
        parents=[parent],
        help="Run the sample stage followed by the render stage.",
    )
    _add_simulate_args(run)
    _add_render_args(run)
    run.set_defaults(handler=_run_run)

    return parser


def _arguments_overview() -> str:
    """Format the arguments of every subcommand for the top-level help.

    The top-level parser only knows the subcommand names, so its own
    help would omit ``config`` and every option. This text is built
    from the same ``_add_*`` functions that fill the subparsers and
    is appended to ``polnet -h`` as its epilog.

    Returns:
        str: The help sections, one per group of arguments, titled
        with the subcommands that accept them.
    """
    overview = argparse.ArgumentParser(
        prog="polnet", usage=argparse.SUPPRESS, add_help=False
    )
    _add_common_args(overview.add_argument_group("arguments of every command"))
    _add_simulate_args(
        overview.add_argument_group("options of simulate and run")
    )
    _add_render_args(overview.add_argument_group("options of render and run"))
    _add_tomo_arg(overview.add_argument_group("options of render only"))
    return overview.format_help()


def _add_common_args(parser: "argparse._ActionsContainer") -> None:
    """Add the arguments every subcommand takes to ``parser``.

    Args:
        parser (argparse._ActionsContainer): Parser or argument group
            to extend.
    """
    parser.add_argument(
        "config",
        type=str,
        help="Path to the YAML configuration file.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="Increase console verbosity: -v for INFO, -vv for DEBUG "
        "(default: WARNING).",
    )
    parser.add_argument(
        "-o",
        "--log-dir",
        type=str,
        default=None,
        help="Directory for log files (default: output folder from config).",
    )


def _add_simulate_args(parser: "argparse._ActionsContainer") -> None:
    """Add the sample-stage options (``simulate`` and ``run``) to ``parser``.

    Args:
        parser (argparse._ActionsContainer): Parser or argument group
            to extend.
    """
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=None,
        help="Override the random seed from the config.",
    )
    parser.add_argument(
        "-n",
        "--ntomos",
        type=int,
        default=None,
        help="Override the number of tomograms from the config.",
    )
    parser.add_argument(
        "--export-csv",
        action="store_true",
        help="Also write the tab-separated tomo_NNN_motif_list.csv "
        "text export (default: off).",
    )


def _add_tomo_arg(parser: "argparse._ActionsContainer") -> None:
    """Add ``--tomo`` (``render`` only) to ``parser``.

    ``run`` renders every ``Tomo*`` directory under ``folders.output``
    after simulating, so it does not take this option.

    Args:
        parser (argparse._ActionsContainer): Parser or argument group
            to extend.
    """
    parser.add_argument(
        "--tomo",
        type=int,
        default=None,
        help="Render only the TomoNNN with this index (default: "
        "every tomogram directory under folders.output).",
    )


def _add_render_args(parser: "argparse._ActionsContainer") -> None:
    """Add the render-stage options (``render`` and ``run``) to ``parser``.

    Args:
        parser (argparse._ActionsContainer): Parser or argument group
            to extend.
    """
    parser.add_argument(
        "--v-size",
        type=float,
        default=None,
        help="Override the render voxel size from the config, in A.",
    )
    parser.add_argument(
        "--outputs",
        type=str,
        default=None,
        help="Comma-separated override of the requested outputs, "
        "e.g. 'density,labels'.",
    )
    parser.add_argument(
        "--device",
        type=str,
        default=None,
        help="Override the render device: 'cpu', 'cuda', "
        "'cuda:0,cuda:1', or 'auto'.",
    )
    parser.add_argument(
        "--label-occupancy",
        type=float,
        default=None,
        help="Override the occupancy threshold a voxel must meet to "
        "be labelled, in (0, 1].",
    )
    parser.add_argument(
        "--supersample",
        type=int,
        default=None,
        help="Override the render supersampling factor (an integer >= 1).",
    )
    parser.add_argument(
        "--supersample-taper",
        type=float,
        default=None,
        help="Override the raised-cosine taper start of the supersampled "
        "render, as a fraction of Nyquist in (0, 1].",
    )


def _yaml_error_text(path: Path, exc: yaml.YAMLError) -> str:
    """Format a YAML syntax error with the file, the line and the column.

    Args:
        path (Path): The configuration file that was being read.
        exc (yaml.YAMLError): The error PyYAML raised.

    Returns:
        str: One line: the file, the 1-based line and column of the
        problem, the problem as PyYAML words it and, when PyYAML gives
        one, what it was parsing and where that started. An error
        without a position keeps PyYAML's own text.
    """
    mark = getattr(exc, "problem_mark", None)
    problem = getattr(exc, "problem", None)
    if mark is None or problem is None:
        return f"{path} is not valid YAML: {exc}"
    text = (
        f"{path} is not valid YAML at line {mark.line + 1}, "
        f"column {mark.column + 1}: {problem}"
    )
    context = getattr(exc, "context", None)
    context_mark = getattr(exc, "context_mark", None)
    if context and context_mark is not None:
        text += (
            f" ({context} that starts at line {context_mark.line + 1}, "
            f"column {context_mark.column + 1})"
        )
    elif context:
        text += f" ({context})"
    if "\\t" in problem:
        text += ". YAML is indented with spaces, not tabs"
    return text + "."


def _yaml_kind(value: object) -> str:
    """Describe what a YAML value is, for an error message."""
    if isinstance(value, list):
        return "a list ('- item' lines)"
    if isinstance(value, dict):
        return "a mapping ('key: value' lines)"
    return f"the single value {value!r}"


def _section_line(path: Path, section: str) -> int | None:
    """Return the 1-based line of a top-level section of a YAML file.

    Args:
        path (Path): The configuration file.
        section (str): The name of a top-level key.

    Returns:
        int | None: The line of the key (the last one when it is
        repeated, the one PyYAML keeps), or ``None`` when the file
        cannot be read again or has no such key.
    """
    try:
        with open(path, "r", encoding="utf-8") as f:
            root = yaml.compose(f, Loader=yaml.SafeLoader)
    except (OSError, yaml.YAMLError):
        return None
    line = None
    if isinstance(root, yaml.MappingNode):
        for key_node, _ in root.value:
            if key_node.value == section:
                line = key_node.start_mark.line + 1
    return line


def _config_problem(
    path: Path,
    config: object,
    required_sections: tuple[str, ...],
    optional_sections: tuple[str, ...] = (),
) -> str | None:
    """Return what is wrong with the layout of a parsed config, if anything.

    Args:
        path (Path): The configuration file, named in the message.
        config (object): What ``yaml.safe_load`` returned for it.
        required_sections (tuple[str, ...]): Top-level keys that must be
            present, each holding a mapping.
        optional_sections (tuple[str, ...]): Top-level keys the command
            also reads when they are there; one that is present must
            hold a mapping as well.

    Returns:
        str | None: The message of the first problem found (the file is
        empty, its top level is not a mapping, a required section is
        missing, or a section the command reads is empty or not a
        mapping, with its line), or ``None`` when there is none. Every
        message names the file.
    """
    if config is None:
        return f"Configuration file {path} is empty."
    if not isinstance(config, dict):
        return (
            f"Configuration file {path} must hold sections ('folders:', "
            "'global:', 'sample:', 'render:'), but it holds "
            f"{_yaml_kind(config)}."
        )
    for section in required_sections + optional_sections:
        if section not in config:
            if section in required_sections:
                return f"Configuration file {path} has no '{section}' section."
            continue
        if isinstance(config[section], dict):
            continue
        line = _section_line(path, section)
        where = f"{path}" if line is None else f"{path} (line {line})"
        if config[section] is None:
            return (
                f"Section '{section}' of {where} is empty; it must hold "
                "'key: value' lines."
            )
        return (
            f"Section '{section}' of {where} must hold 'key: value' "
            f"lines, but it holds {_yaml_kind(config[section])}."
        )
    return None


def _load_config(
    path: Path,
    required_sections: tuple[str, ...],
    optional_sections: tuple[str, ...] = (),
) -> dict | None:
    """Load a YAML config file and check its top-level sections.

    Args:
        path (Path): Path to the YAML configuration file.
        required_sections (tuple[str, ...]): Top-level keys that must be
            present, each holding a mapping.
        optional_sections (tuple[str, ...]): Top-level keys the command
            reads when they are there (``global`` in ``polnet render``,
            for the seed); one that is present must hold a mapping.

    Returns:
        dict | None: The parsed config dict, or ``None`` if the file
        does not exist, is not valid YAML, is empty or is not a mapping
        at its top level, if a required section is missing, or if a
        section the command reads is not a mapping (an error has
        already been printed to stderr).
    """
    if not path.exists():
        print(
            f"Error: Configuration file {path} does not exist.",
            file=sys.stderr,
        )
        return None

    try:
        with open(path, "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)
    except yaml.YAMLError as exc:
        print(f"Error: {_yaml_error_text(path, exc)}", file=sys.stderr)
        return None

    problem = _config_problem(
        path, config, required_sections, optional_sections
    )
    if problem is not None:
        print(f"Error: {problem}", file=sys.stderr)
        return None
    return config


def _setup_logging(config: dict, args: argparse.Namespace) -> Path | None:
    """Resolve ``folders.root``/``output`` and start logging.

    A ``folders.root`` that is absent or ``None`` is set, in ``config``
    itself, to the current working directory; the output directory is
    ``folders.output`` under that root. Logging is initialised against
    ``-o/--log-dir`` when given, else against that output directory.

    Args:
        config (dict): Parsed config, mutated to fill in
            ``folders.root``.
        args (argparse.Namespace): Parsed CLI arguments (``verbose``,
            ``log_dir``, and ``config``, the file the error names).

    Returns:
        Path | None: The resolved output directory, or ``None`` if
        ``folders.output`` is missing or left empty (``output:``); an
        error that names the configuration file has then already been
        printed to stderr.
    """
    root = config["folders"].get("root", None)
    if root is None:
        root = Path.cwd()
        config["folders"]["root"] = str(root)
    root = Path(root)

    if config["folders"].get("output", None) is None:
        print(
            f"Error: Configuration file {Path(args.config)} has no 'output' "
            "key in its 'folders' section.",
            file=sys.stderr,
        )
        return None
    out_dir = root / config["folders"]["output"]

    log_dir = Path(args.log_dir) if args.log_dir is not None else out_dir

    if args.verbose >= 2:
        console_level = logging.DEBUG
    elif args.verbose == 1:
        console_level = logging.INFO
    else:
        console_level = logging.WARNING

    setup_logger(log_folder=log_dir, console_level=console_level)
    logger.debug("Console log level: %s", logging.getLevelName(console_level))
    return out_dir


def _save_config_copy(
    config_path: Path, out_dir: Path, argv: list[str]
) -> None:
    """Copy the config into the output folder and append the command line.

    The copy keeps the file's name and replaces one left there by an
    earlier run. The comment block appended to it records the command as
    ``polnet`` followed by ``argv`` joined with spaces (no shell quoting).

    When ``config_path`` is that copy itself (a command started from the
    file an earlier run left in the output folder, or a configuration
    kept there), nothing is copied and the block is appended to the file
    as it is, so it holds one block per command run from it. The blocks
    are YAML comments: the file parses to the same configuration.

    Args:
        config_path (Path): Original config file.
        out_dir (Path): Destination output directory (must already
            exist).
        argv (list[str]): The CLI arguments the run was launched with
            (excluding the program name).
    """
    saved_config = out_dir / config_path.name
    if saved_config.exists() and saved_config.samefile(config_path):
        logger.debug(
            "Config %s is already in the output folder; not copied.",
            saved_config,
        )
    else:
        shutil.copy2(config_path, saved_config)

    cli_cmd = "polnet " + " ".join(argv)
    with open(saved_config, "a", encoding="utf-8") as f:
        f.write(
            "\n# ---------------------------------------------------------\n"
        )
        f.write("# Command used to generate these tomograms:\n")
        f.write(f"#   {cli_cmd}\n")
        f.write(
            "# ---------------------------------------------------------\n"
        )

    logger.debug("Config saved to %s", saved_config)


def _warn_stale_renders(
    out_dir: Path,
    config: dict,
    render_v_size: float | None = None,
    render_outputs: list[str] | None = None,
) -> None:
    """Warn when the sample stage will leave renders of an earlier scene.

    ``polnet simulate`` and ``polnet run`` write a new scene into the
    ``TomoNNN`` directories of ``folders.output``; the renders an
    earlier scene left there stay (volumes, render records and
    ``tem_<v>A`` directories). One warning names them (those of the
    first three directories, and the number of the others). Nothing is
    deleted and the run goes on.

    Args:
        out_dir (Path): The output directory.
        config (dict): The parsed config; ``global.ntomos`` (``-n``
            applied) gives the directories the run writes.
        render_v_size (float | None): The voxel size in A at which this
            command renders the new scene (``polnet run``). ``None``
            (``polnet simulate``) reports every render.
        render_outputs (list[str] | None): With ``render_v_size``, the
            outputs this command renders: what it writes again is not
            reported, every other render is, whatever its voxel size
            or kind (:func:`~polnet.pipeline.stale_renders`).
    """
    found = stale_renders(
        out_dir,
        config["global"].get("ntomos"),
        keep_v_size=render_v_size,
        keep_outputs=render_outputs,
    )
    if not found:
        return
    listed = "; ".join(
        f"{name}: {', '.join(files)}"
        for name, files in list(found.items())[:3]
    )
    if len(found) > 3:
        listed += f"; and {len(found) - 3} more tomogram folder(s)"
    if render_v_size is None:
        logger.warning(
            "%s holds render outputs of an earlier scene (%s). "
            "polnet simulate replaces the scene and leaves them as they "
            "are, so they may no longer match it: render again (polnet "
            "render), or use a new folders.output.",
            out_dir,
            listed,
        )
    else:
        logger.warning(
            "%s holds render outputs of an earlier scene that this run "
            "does not write again (%s). This run replaces the scene and "
            "renders only %s at %g A, so they may no longer match it: "
            "render them again (polnet render, with --v-size and "
            "--outputs as needed), or use a new folders.output.",
            out_dir,
            listed,
            ", ".join(render_outputs or []) or "every output",
            render_v_size,
        )


def _error_text(exc: Exception) -> str:
    """Return the message of an error of the pipeline, for the log.

    ``str()`` of a ``KeyError`` is the ``repr`` of its argument, so a
    message would come out between quotes (``"Config missing 'ntomos'
    in 'global' section."``). A ``KeyError`` raised with one message
    gives that message as it is; every other error gives ``str(exc)``.
    """
    if (
        isinstance(exc, KeyError)
        and len(exc.args) == 1
        and isinstance(exc.args[0], str)
    ):
        return exc.args[0]
    return str(exc)


def _render_overrides(args: argparse.Namespace) -> dict:
    """Build the render-overrides dict from the render flags given."""
    overrides = {}
    if args.v_size is not None:
        overrides["v_size"] = args.v_size
    if args.outputs is not None:
        overrides["outputs"] = args.outputs.split(",")
    if args.device is not None:
        overrides["device"] = args.device
    if args.label_occupancy is not None:
        overrides["label_occupancy"] = args.label_occupancy
    if args.supersample is not None:
        overrides["supersample"] = args.supersample
    if args.supersample_taper is not None:
        overrides["supersample_taper"] = args.supersample_taper
    return overrides


def _run_simulate(args: argparse.Namespace, argv: list[str]) -> int:
    """Handle ``polnet simulate``: sample stage only.

    Renders an earlier scene left in the tomogram directories this run
    writes are reported first (:func:`_warn_stale_renders`).

    Returns:
        int: 0 on success, 1 on failure.
    """
    config_path = Path(args.config)
    config = _load_config(config_path, ("folders", "global", "sample"))
    if config is None:
        return 1

    out_dir = _setup_logging(config, args)
    if out_dir is None:
        return 1
    logger.debug("Config loaded from %s", config_path)
    warn_unknown_yaml_keys(config_path, config)

    if args.seed is not None:
        config["global"]["seed"] = args.seed
        logger.debug("Random seed overridden to %s", args.seed)
    if args.ntomos is not None:
        config["global"]["ntomos"] = args.ntomos
        logger.debug("Number of tomograms overridden to %s", args.ntomos)

    out_dir.mkdir(parents=True, exist_ok=True)
    _save_config_copy(config_path, out_dir, argv)

    try:
        _warn_stale_renders(out_dir, config)
        gen_tomos(config, export_csv=args.export_csv)
    except Exception as e:
        logger.error("Pipeline failed: %s", _error_text(e))
        logger.debug("Traceback:", exc_info=True)
        return 1
    return 0


def _run_render(args: argparse.Namespace, argv: list[str]) -> int:
    """Handle ``polnet render``: render stage only.

    Returns:
        int: 0 on success, 1 on failure.
    """
    config_path = Path(args.config)
    config = _load_config(
        config_path, ("folders", "render"), optional_sections=("global",)
    )
    if config is None:
        return 1

    out_dir = _setup_logging(config, args)
    if out_dir is None:
        return 1
    logger.debug("Config loaded from %s", config_path)
    warn_unknown_yaml_keys(config_path, config)

    out_dir.mkdir(parents=True, exist_ok=True)
    _save_config_copy(config_path, out_dir, argv)

    overrides = _render_overrides(args)

    try:
        render_tomos(config, overrides, args.tomo)
    except Exception as e:
        logger.error("Render pipeline failed: %s", _error_text(e))
        logger.debug("Traceback:", exc_info=True)
        return 1
    return 0


def _run_run(args: argparse.Namespace, argv: list[str]) -> int:
    """Handle ``polnet run``: sample stage then render stage.

    Both stages read ``global.seed`` from the same ``config`` (``-s``
    included); each seeds the global generators with it before its work.
    The render configuration is checked first
    (:func:`~polnet.pipeline.check_render`): a render that cannot start
    stops the run before the sample stage. Renders of an earlier scene
    that this run does not write again are reported
    (:func:`_warn_stale_renders`).

    Returns:
        int: 0 on success, 1 on failure.
    """
    config_path = Path(args.config)
    config = _load_config(
        config_path, ("folders", "global", "sample", "render")
    )
    if config is None:
        return 1

    out_dir = _setup_logging(config, args)
    if out_dir is None:
        return 1
    logger.debug("Config loaded from %s", config_path)
    warn_unknown_yaml_keys(config_path, config)

    if args.seed is not None:
        config["global"]["seed"] = args.seed
        logger.debug("Random seed overridden to %s", args.seed)
    if args.ntomos is not None:
        config["global"]["ntomos"] = args.ntomos
        logger.debug("Number of tomograms overridden to %s", args.ntomos)

    out_dir.mkdir(parents=True, exist_ok=True)
    _save_config_copy(config_path, out_dir, argv)

    overrides = _render_overrides(args)

    try:
        render_config = check_render(config, overrides)
        _warn_stale_renders(
            out_dir, config, render_config.v_size, render_config.outputs
        )
        gen_tomos(config, export_csv=args.export_csv)
        render_tomos(config, overrides, None)
    except Exception as e:
        logger.error("Pipeline failed: %s", _error_text(e))
        logger.debug("Traceback:", exc_info=True)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(app())
