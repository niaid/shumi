"""
Utilities for managing external tool dependencies.

This module provides functions to check for the availability of external
bioinformatics tools required by shumi's sequencing simulation modules.
"""

import logging
import shutil
import subprocess
from pathlib import Path
from typing import Optional, Dict, List

logger = logging.getLogger(__name__)


class ToolNotFoundError(Exception):
    """Raised when a required external tool is not found."""
    pass


class ToolCheckWarning(Warning):
    """Warning for optional tools that are not found."""
    pass


def find_executable(tool_name: str) -> Optional[Path]:
    """
    Find an executable in the system PATH.

    Args:
        tool_name: Name of the executable to find

    Returns:
        Path to the executable if found, None otherwise
    """
    path = shutil.which(tool_name)
    return Path(path) if path else None


def check_tool(tool_name: str, required: bool = True, version_flag: str = '--version') -> Optional[Path]:
    """
    Check if an external tool is available and optionally get its version.

    Args:
        tool_name: Name of the tool to check
        required: If True, raises ToolNotFoundError when tool is missing.
                 If False, logs a warning and returns None.
        version_flag: Flag to use for version checking (default: '--version')

    Returns:
        Path to the tool if found, None if not found and not required

    Raises:
        ToolNotFoundError: If tool is required but not found
    """
    tool_path = find_executable(tool_name)

    if tool_path is None:
        msg = f"External tool '{tool_name}' not found in PATH"
        if required:
            logger.error(msg)
            raise ToolNotFoundError(msg)
        else:
            logger.warning(msg)
            return None

    # Try to get version information
    try:
        result = subprocess.run(
            [str(tool_path), version_flag],
            capture_output=True,
            text=True,
            timeout=5
        )
        version_info = result.stdout.strip() or result.stderr.strip()
        if version_info:
            # Take only first line to avoid verbose output
            version_line = version_info.split('\n')[0]
            logger.debug(f"Found {tool_name}: {version_line}")
    except (subprocess.SubprocessError, subprocess.TimeoutExpired):
        logger.debug(f"Found {tool_name} at {tool_path} (version check failed)")

    return tool_path


def check_multiple_tools(tools: Dict[str, bool]) -> Dict[str, Optional[Path]]:
    """
    Check multiple tools at once.

    Args:
        tools: Dictionary mapping tool names to whether they're required
               Example: {'samtools': True, 'ccs': False}

    Returns:
        Dictionary mapping tool names to their paths (or None if not found)

    Raises:
        ToolNotFoundError: If any required tool is not found
    """
    results = {}
    for tool_name, is_required in tools.items():
        results[tool_name] = check_tool(tool_name, required=is_required)
    return results


def get_pbsim_data_model(pbsim_path: Optional[Path] = None,
                         model_name: str = 'ERRHMM-SEQUEL.model') -> Path:
    """
    Locate the PBSIM error model data file.

    PBSIM typically installs data models relative to the executable location.
    This function searches common installation patterns.

    Args:
        pbsim_path: Path to pbsim executable (if None, will search PATH)
        model_name: Name of the model file (default: 'ERRHMM-SEQUEL.model')

    Returns:
        Path to the model file

    Raises:
        FileNotFoundError: If model file cannot be located
    """
    if pbsim_path is None:
        pbsim_path = find_executable('pbsim')
        if pbsim_path is None:
            raise ToolNotFoundError("pbsim not found in PATH")

    # Common locations relative to pbsim binary
    search_paths = [
        pbsim_path.parent.parent / 'data' / model_name,  # ../data/
        pbsim_path.parent.parent / 'share' / 'pbsim' / model_name,  # ../share/pbsim/
        pbsim_path.parent.parent / 'share' / 'pbsim2' / model_name,  # ../share/pbsim2/
        Path('/usr/share/pbsim') / model_name,  # System install
        Path('/usr/local/share/pbsim') / model_name,  # Local install
    ]

    for model_path in search_paths:
        if model_path.exists():
            logger.debug(f"Found PBSIM model: {model_path}")
            return model_path

    # If not found, provide helpful error message
    searched = '\n  '.join(str(p) for p in search_paths)
    raise FileNotFoundError(
        f"Could not locate PBSIM model file '{model_name}'.\n"
        f"Searched locations:\n  {searched}\n"
        f"Please ensure PBSIM is properly installed with data models."
    )


def check_pbccs_dependencies() -> Dict[str, Optional[Path]]:
    """
    Check all dependencies required for PacBio CCS simulation.

    Returns:
        Dictionary of tool names to their paths

    Raises:
        ToolNotFoundError: If any required tool is missing
    """
    logger.info("Checking PacBio CCS simulation dependencies...")

    required_tools = {
        'pbsim': True,
        'samtools': True,
        'ccs': True,  # PacBio ccs tool
        'seqkit': True,
    }

    tools = check_multiple_tools(required_tools)

    # Also check for PBSIM data model
    try:
        model_path = get_pbsim_data_model(tools['pbsim'])
        tools['pbsim_model'] = model_path
    except FileNotFoundError as e:
        logger.error(str(e))
        raise ToolNotFoundError("PBSIM model file not found")

    logger.info("All PacBio CCS dependencies found")
    return tools


def check_ont_dependencies(model_name: str = 'QSHMM-ONT.model') -> Dict[str, Optional[Path]]:
    """
    Check all dependencies required for ONT simulation.

    Args:
        model_name: Name of the ONT quality score model

    Returns:
        Dictionary of tool names to their paths

    Raises:
        ToolNotFoundError: If any required tool is missing
    """
    logger.info(f"Checking ONT simulation dependencies...")

    required_tools = {
        'pbsim': True,
        'samtools': True,
        'seqkit': True,
    }

    tools = check_multiple_tools(required_tools)

    # Check for ONT model
    pbsim_path = tools['pbsim']
    search_paths = [
        pbsim_path.parent.parent / 'data' / model_name,
        pbsim_path.parent.parent / 'share' / 'pbsim' / model_name,
        pbsim_path.parent.parent / 'share' / 'pbsim3' / model_name,
        Path('/usr/share/pbsim') / model_name,
        Path('/usr/local/share/pbsim') / model_name,
    ]

    model_path = None
    for path in search_paths:
        if path.exists():
            model_path = path
            break

    if model_path is None:
        searched = '\n  '.join(str(p) for p in search_paths)
        raise FileNotFoundError(
            f"Could not locate pbsim ONT model '{model_name}'.\n"
            f"Searched locations:\n  {searched}"
        )

    tools['ont_model'] = model_path
    logger.info("All ONT dependencies found")
    return tools


def get_tool_versions(tool_names: List[str]) -> Dict[str, str]:
    """
    Get version strings for a list of tools.

    Args:
        tool_names: List of tool names to check

    Returns:
        Dictionary mapping tool names to version strings
    """
    versions = {}
    for tool_name in tool_names:
        tool_path = find_executable(tool_name)
        if tool_path is None:
            versions[tool_name] = "NOT FOUND"
            continue

        try:
            result = subprocess.run(
                [str(tool_path), '--version'],
                capture_output=True,
                text=True,
                timeout=5
            )
            version_output = result.stdout.strip() or result.stderr.strip()
            # Extract first line
            versions[tool_name] = version_output.split('\n')[0] if version_output else "UNKNOWN"
        except (subprocess.SubprocessError, subprocess.TimeoutExpired):
            versions[tool_name] = "UNKNOWN"

    return versions


def log_dependency_versions(tools: List[str]):
    """
    Log version information for all specified tools.

    Args:
        tools: List of tool names to log
    """
    versions = get_tool_versions(tools)
    logger.info("Tool versions:")
    for tool, version in versions.items():
        logger.info(f"  {tool}: {version}")