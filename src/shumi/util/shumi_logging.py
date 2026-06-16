import logging
import logging.handlers
import platform
import random
import subprocess
from pathlib import Path
from typing import Optional
from .shumi_logo import SHUMI_ASCII_LOGO
from .. import __version__


class LowerLevelFormatter(logging.Formatter):
    def format(self, record):
        record.levelname = record.levelname.lower()
        return super().format(record)


FULL_LOG_FORMAT = "%(asctime)s [%(levelname)s] (pid=%(process)d) %(name)s: %(message)s"
STDERR_LOG_FORMAT = "%(asctime)s %(name)s: %(message)s"
DATE_FORMAT = "%m-%d-%y %H:%M:%S"


def generate_seed(digits=10):
    """Generate a random number with the given number of digits"""
    return random.randint(10 ** (digits - 1), 10 ** digits - 1)


def prepare_dict_summary(data_dict, tabs=1):
    """
     Convert dictionary to printable string with CLI flag notation.

     Args:
         data_dict: Dictionary with keys in underscore notation

     Returns:
         String with key-value pairs formatted as CLI flags
     """
    lines = []
    tab_str = "\t"*tabs

    for key, value in data_dict.items():
        # Convert underscore_notation to --cli-flag-notation
        cli_flag = "--" + key.replace("_", "-")
        lines.append(f"{tab_str}{cli_flag}: {value}")

    return "\n".join(lines)


def get_log_dir(base_dir: str | Path, create: bool = True) -> Path:
    base = Path(base_dir)
    if create:
        base.mkdir(parents=True, exist_ok=True)
    return base


def setup_logging(log_dir: Optional[str | Path] = None,
                  log_name: str = "shumi",
                  level: int = logging.INFO,
                  to_stderr: bool = True) -> Path | None:
    """
    Configure root logger for a SHUMI run.

    Returns the log file path.
    """
    logging.shutdown()  # in case of re-config

    log_file_path: Path | None = None

    handlers: list[logging.Handler] = []

    # File handler if log_dir given
    if log_dir is not None:
        log_dir_path = get_log_dir(log_dir)
        log_file_path = log_dir_path / f"{log_name}.log"
        fh = logging.FileHandler(log_file_path, mode="w", encoding="utf-8")
        fh.setFormatter(LowerLevelFormatter(FULL_LOG_FORMAT, DATE_FORMAT))
        fh.setLevel(logging.DEBUG)
        handlers.append(fh)

    # Stream handler (stderr)
    if to_stderr:
        sh = logging.StreamHandler()
        sh.setFormatter(LowerLevelFormatter(STDERR_LOG_FORMAT, DATE_FORMAT))
        sh.setLevel(level)
        handlers.append(sh)

    root = logging.getLogger()
    root.setLevel(logging.DEBUG)

    # Remove any existing handlers
    for h in list(root.handlers):
        root.removeHandler(h)

    for h in handlers:
        root.addHandler(h)

    # quieter third-party libs if needed
    logging.getLogger("h5py").setLevel(logging.WARNING)
    logging.getLogger("matplotlib").setLevel(logging.WARNING)

    return log_file_path


def log_run_context(logger: logging.Logger) -> None:
    logger.info('Initializing shUMI.')
    logger.info("\n" + SHUMI_ASCII_LOGO + "\n\nWritten by P. Radecki\n"
                                          "Developed at the Vaccine Research Center, NIAID, NIH, Bethesda MD USA")

    logger.info("Python version: %s", platform.python_version())
    logger.info("shumi version: %s", __version__)

    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"],
                                         stderr=subprocess.DEVNULL).decode().strip()
        logger.info("Git commit: %s", commit)
    except Exception:
        logger.debug("Git commit not available")
