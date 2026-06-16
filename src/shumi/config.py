"""
Configuration loading and validation for SHUMI full pipeline.
"""

from __future__ import annotations

import argparse

import yaml
import re
from pathlib import Path
from typing import Any, Dict

from .populate import validate_args as populate_validate_args
from .cli import build_parser
from .util.shumi_logging import generate_seed

import logging

logger = logging.getLogger(__name__)


CLI_OVERRIDE_TYPES = {
    "out_dir": str,
    "run_id": str,
    "seed": int,
    "threads": int,
    "log_level": str,
}

CLI_OVERRIDE_FLAGS = {
    "--out-dir": "out_dir",
    "--run-id": "run_id",
    "--seed": "seed",
    "--threads": "threads",
    "--log-level": "log_level",
}

CLI_OVERRIDE_DEFAULTS = {
    "out_dir": "shumi_out/",
    "run_id": None,
    "seed": None,
    "threads": 1,
    "log_level": "INFO",
}


CONFIG_ARGUMENT_SUGGESTIONS = {
    ("populate", "n_haps"): "nhaps",
}


def _unknown_config_argument(section_name: str, arg: str) -> ValueError:
    suggestion = CONFIG_ARGUMENT_SUGGESTIONS.get((section_name, arg))
    message = f"Unknown '{section_name}' argument '{arg}'"
    if suggestion is not None:
        message += f". Did you mean '{suggestion}'?"
    return ValueError(message)


def _parse_bool(value: Any) -> bool:
    """Coerce common config-file boolean spellings to bool."""
    if isinstance(value, bool):
        return value

    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in {"1", "true", "t", "yes", "y", "on"}:
            return True
        if normalized in {"0", "false", "f", "no", "n", "off"}:
            return False

    raise ValueError(f"Cannot interpret {value!r} as a boolean.")


def _load_cli_types() -> Dict[str, Dict[str, Any]]:
    """Load argument type coercers from the CLI parser."""
    parser = build_parser()
    argument_types: Dict[str, Dict[str, Any]] = {
        "full": {},
        "populate": {},
        "umi": {},
        "pcr": {},
        "pbccs": {},
        "ont": {},
        "genericseq": {},
    }

    for subparser_actions in parser._subparsers._actions:
        if not subparser_actions.choices:
            continue
        for subcommand, subcommand_parser in subparser_actions.choices.items():
            for action in subcommand_parser._actions:
                if action.dest in {"help", "version", "func", "command"}:
                    continue

                if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
                    argument_types[subcommand][action.dest] = _parse_bool
                elif action.type is not None:
                    argument_types[subcommand][action.dest] = action.type

    logger.debug("Loaded argument coercion rules: %s", argument_types)
    return argument_types


def coerce_config_types(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Coerce config values using the same types defined by the CLI parser."""
    argument_types = _load_cli_types()
    section_map = {
        "global": argument_types["full"],
        "populate": argument_types["populate"],
        "umi": argument_types["umi"],
        "pcr": argument_types["pcr"],
        "pbccs": argument_types["pbccs"],
        "ont": argument_types["ont"],
        "genericseq": argument_types["genericseq"],
    }

    for section_name, coercers in section_map.items():
        section = cfg.get(section_name)
        if not isinstance(section, dict):
            continue

        for key, value in list(section.items()):
            if value is None:
                continue

            coercer = coercers.get(key)
            if coercer is None:
                continue

            try:
                section[key] = coercer(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Invalid value for '{section_name}.{key}': {value!r}"
                ) from exc

    return cfg


def load_config(path: str | Path,
                cli_args: None | argparse.Namespace = None) -> Dict[str, Any]:
    """
    Load, validate, and fully resolve a shumi YAML config file.

    Returns a Python dict for pipeline.run_pipeline().
    """
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")

    with open(path, "r") as f:
        cfg = yaml.safe_load(f)

    if not isinstance(cfg, dict):
        raise ValueError("Config file must contain a YAML mapping at top level.")

    cfg['config'] = path
    cfg = apply_cli_override(cfg, cli_args=cli_args)

    cfg = apply_defaults(cfg)
    cfg = coerce_config_types(cfg)
    validate_config(cfg)
    cfg = resolve_interpolations(cfg)

    return cfg


def _coerce_cli_override(attr: str, value: Any) -> Any:
    try:
        return CLI_OVERRIDE_TYPES[attr](value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid value for '--{attr.replace('_', '-')}': {value!r}") from exc


def _overrides_from_cli_tokens(tokens: list[str]) -> Dict[str, Any]:
    overrides: Dict[str, Any] = {}

    if tokens and tokens[0] == "full":
        tokens = tokens[1:]

    idx = 0
    while idx < len(tokens):
        flag = tokens[idx]

        if flag.startswith("--config="):
            idx += 1
            continue

        if flag == "--config":
            idx += 2
            continue

        inline_value = None
        if "=" in flag:
            flag, inline_value = flag.split("=", 1)

        attr = CLI_OVERRIDE_FLAGS.get(flag)
        if attr is None:
            idx += 1
            continue

        if inline_value is not None:
            overrides[attr] = _coerce_cli_override(attr, inline_value)
            idx += 1
            continue

        if idx + 1 >= len(tokens):
            raise ValueError(f"Missing value for CLI override '{flag}'")

        overrides[attr] = _coerce_cli_override(attr, tokens[idx + 1])
        idx += 2

    return overrides


def _overrides_from_namespace(cli_args: argparse.Namespace) -> Dict[str, Any]:
    overrides: Dict[str, Any] = {}
    for attr, default in CLI_OVERRIDE_DEFAULTS.items():
        value = getattr(cli_args, attr, default)
        if value != default:
            overrides[attr] = _coerce_cli_override(attr, value)
    return overrides


def _extract_cli_overrides(cli_args: None | argparse.Namespace) -> Dict[str, Any]:
    if cli_args is None:
        return {}

    tokens = getattr(cli_args, "_cli_tokens", None)
    if tokens is not None:
        return _overrides_from_cli_tokens(list(tokens))

    return _overrides_from_namespace(cli_args)


def apply_cli_override(cfg: Dict[str, Any],
                       cli_args: None | argparse.Namespace = None) -> Dict[str, Any]:
    cfg.setdefault("global", {})

    for attr, value in _extract_cli_overrides(cli_args).items():
        flag = f"--{attr.replace('_', '-')}"
        logger.info("Overriding config global.%s from CLI flag '%s'", attr, flag)
        cfg["global"][attr] = value

    return cfg


def load_cli_defaults():
    # Load default values from CLI arguments defined in cli.py
    # This allows us to programatically refer to the defaults when parsing the config file.

    arguments = {'full': dict(),
                 'populate': dict(),
                 'umi': dict(),
                 'pcr': dict(),
                 'pbccs': dict(),
                 'ont': dict(),
                 'genericseq': dict()}

    parser = build_parser()

    for subparser_actions in parser._subparsers._actions:
        if not subparser_actions.choices:
            continue
        for subcommand in subparser_actions.choices:
            subcommand_parser = subparser_actions.choices[subcommand]
            for action in subcommand_parser._actions:
                for option in action.option_strings:
                    if option:
                        if option in ['-h', '--help']:
                            continue
                        option_formatted = option.lstrip('-').replace('-', '_')
                        arguments[subcommand][option_formatted] = action.default

    logger.debug("Loaded default arguments: %s", arguments)

    return arguments


# ---------------------------------------------------------------------------
# Step 1: apply default structure
# ---------------------------------------------------------------------------

def apply_defaults(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """
    Add any missing sections and defaults.

    This ensures config is well-formed even if the user omits
    non-critical fields.
    """

    default_arguments = load_cli_defaults()
    allowed_sections = {"config", "global", "populate", "umi", "pcr", "pbccs", "ont", "genericseq"}
    unknown_sections = set(cfg) - allowed_sections
    if unknown_sections:
        unknown = ", ".join(sorted(unknown_sections))
        raise ValueError(f"Unknown top-level config section(s): {unknown}")

    cfg.setdefault("global", {})
    g = cfg["global"]
    g.setdefault("log_dir", "{out_dir}")
    g.setdefault("seed", generate_seed(digits=6))
    g.setdefault("run_id", f"shumi_full_{cfg['global']['seed']}")
    for arg in default_arguments['full']:
        if arg not in g:
            g.setdefault(arg, default_arguments['full'][arg])

    cfg.setdefault("populate", {})
    p = cfg["populate"]
    p.setdefault("output", "{out_dir}/{run_id}.molecules.fasta")
    p.setdefault("output_abundances", "{out_dir}/{run_id}.abundances.tsv")
    for arg in default_arguments['populate']:
        if arg not in p:
            if arg in default_arguments['full']:
                continue
            p.setdefault(arg, default_arguments['populate'][arg])
    for arg in p:
        if arg not in default_arguments['populate']:
            raise _unknown_config_argument("populate", arg)

    cfg.setdefault("umi", {})
    u = cfg["umi"]
    u.setdefault("input_molecules", "{populate.output}")
    u.setdefault("abundances", "{populate.output_abundances}")
    u.setdefault("output_templates", "{out_dir}/{run_id}.templates.fasta")
    for arg in default_arguments['umi']:
        if arg not in u:
            if arg in default_arguments['full']:
                continue
        u.setdefault(arg, default_arguments['umi'][arg])
    for arg in u:
        if arg not in default_arguments['umi']:
            raise ValueError(f"Unknown 'umi' argument {arg}")

    cfg.setdefault("pcr", {})
    c = cfg["pcr"]
    c.setdefault("input_templates", "{umi.output_templates}")
    c.setdefault("output_molecules", "{out_dir}/{run_id}.pcr_molecules.fasta")
    for arg in default_arguments['pcr']:
        if arg not in c:
            if arg in default_arguments['full']:
                continue
        c.setdefault(arg, default_arguments['pcr'][arg])
    for arg in c:
        if arg not in default_arguments['pcr']:
            raise ValueError(f"Unknown 'pcr' argument {arg}")

    cfg.setdefault("pbccs", {})
    s = cfg["pbccs"]
    s.setdefault("input_molecules", "{pcr.output_molecules}")
    s.setdefault("output_fastq", "{out_dir}/{run_id}.ccs.fastq.gz")
    for arg in default_arguments['pbccs']:
        if arg not in s:
            if arg in default_arguments['full']:
                continue
        s.setdefault(arg, default_arguments['pbccs'][arg])

    cfg.setdefault("ont", {})
    o = cfg['ont']
    o.setdefault("input_molecules", "{pcr.output_molecules}")
    o.setdefault("output_fastq", "{out_dir}/{run_id}.ont.fastq.gz")
    for arg in default_arguments['ont']:
        if arg not in o:
            if arg in default_arguments['full']:
                continue
        o.setdefault(arg, default_arguments['ont'][arg])

    cfg.setdefault("genericseq", {})
    q = cfg["genericseq"]
    q.setdefault("input_molecules", "{pcr.output_molecules}")
    q.setdefault("output_fastq", "{out_dir}/{run_id}.genericseq.fastq.gz")
    for arg in default_arguments["genericseq"]:
        if arg not in q:
            if arg in default_arguments["full"]:
                continue
        q.setdefault(arg, default_arguments["genericseq"][arg])

    return cfg


# ---------------------------------------------------------------------------
# Step 2: validate required logic
# ---------------------------------------------------------------------------

def validate_config(cfg: Dict[str, Any]) -> None:
    """
    Validate config structure and key invariants between stages.
    """

    # If populate disabled, user must provide input_fasta
    cfg["populate"] = populate_validate_args(cfg["populate"])
    # if (cfg["populate"]["input_fasta"] is None and
    #         cfg["populate"]["random"] is None and
    #         cfg["populate"]["input_pop"] is None):
    #     raise ValueError(
    #         "populate requires one of: \n\t--random L\n\t--input-fasta path\n\t--input-pop path"
    #     )

    # Optional: add more validations—e.g., positive cycle counts, probabilities in [0,1], etc.


# ---------------------------------------------------------------------------
# Step 3: interpolation (nested placeholders)
# ---------------------------------------------------------------------------

_INTERP_PATTERN = re.compile(r"\{([^}]+)\}")


def resolve_interpolations(cfg: Dict[str, Any]) -> Dict[str, Any]:
    """
    Resolve placeholders like:
        {out_dir}
        {populate.output}
        {pcr.output_molecules}

    Works recursively through nested dicts and lists.
    """
    flat = flatten_dict(cfg)

    def replace_one(value: str) -> str:
        """Replace all {key} patterns using flattened config."""

        def repl(match):
            key = match.group(1)
            if key not in flat:
                raise KeyError(f"Unknown config interpolation key: '{key}'")
            return str(flat[key])

        return _INTERP_PATTERN.sub(repl, value)

    # Walk the structure and substitute
    def walk(obj):
        if isinstance(obj, dict):
            return {k: walk(v) for k, v in obj.items()}
        elif isinstance(obj, list):
            return [walk(v) for v in obj]
        elif isinstance(obj, str):
            # Allow repeated interpolation until stable
            new = obj
            while True:
                replaced = replace_one(new)
                if replaced == new:
                    break
                new = replaced
            return new
        else:
            return obj

    cfg_resolved = walk(cfg)
    # logger(cfg_resolved)

    return cfg_resolved


# Helper functions

def flatten_dict(cfg: Dict[str, Any], parent: str = "") -> Dict[str, Any]:
    """
    Flatten nested dict into a map:
        {"global.seed": 123, "pcr.output_molecules": "...", ...}
    Also supports bare keys like "out_dir".
    """
    items = {}
    for k, v in cfg.items():
        key = f"{parent}.{k}" if parent else k
        if isinstance(v, dict):
            items.update(flatten_dict(v, key))
        else:
            items[key] = v
            # also store last component (e.g., "out_dir")
            items[k] = v
    return items
