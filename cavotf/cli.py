# =============================================================================
#  Project:     cavOTF.py
#  File:        cli.py
#  Author:      Amir H. Amini <amiramini@tamu.edu>
#  Modified by: Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 03/30/2026
#
#  Description:
#      Command-line interface for cavOTF.py simulations, including argument
#      parsing and workflow execution.
# =============================================================================

from __future__ import annotations

import time
import sys

import argparse
import logging
from pathlib import Path
from typing import Optional

from .config import ConfigError, load_config
from .workflow import run_workflow, validate_workflow


LOG_LEVELS = {
    "DEBUG": logging.DEBUG,
    "INFO": logging.INFO,
    "WARNING": logging.WARNING,
    "ERROR": logging.ERROR,
}


def _print_banner() -> None:
        banner = r"""
▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒
╔═══════════════════════════════════════════════════════════╗
║     ██████╗ █████╗ ██╗   ██╗ ██████╗ ████████╗███████╗    ║
║    ██╔════╝██╔══██╗██║   ██║██╔═══██╗╚══██╔══╝██╔════╝    ║
║    ██║     ███████║██║   ██║██║   ██║   ██║   █████╗      ║
║    ██║     ██╔══██║╚██╗ ██╔╝██║   ██║   ██║   ██╔══╝      ║
║    ╚██████╗██║  ██║ ╚████╔╝ ╚██████╔╝   ██║   ██║         ║
║     ╚═════╝╚═╝  ╚═╝  ╚═══╝   ╚═════╝    ╚═╝   ╚═╝         ║
╠═══════════════════════════════════════════════════════════╣
║      Mandal Group • Texas A&M University • 2025-2026      ║
╚═══════════════════════════════════════════════════════════╝
      This software implements the method published in:

     "On-the-fly cavity-molecular dynamics of vibrational
                         polaritons"
        S. Wickramasinghe, A. Amini, and A. Mandal
       Phys. Chem. Chem. Phys. (2026) | 10.1039/D5CP04879F.

    Please cite the above reference in any publications or 
    technical reports resulting from the use of this code.
▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒▒
"""
        encoding = getattr(sys.stdout, "encoding", None) or "ascii"
        try:
            banner.encode(encoding)
        except UnicodeEncodeError:
            banner = (
                "=" * 60 + "\n"
                "cavOTF | Mandal Group | Texas A&M University\n"
                "On-the-fly cavity molecular dynamics\n"
                "Wickramasinghe, Amini, and Mandal (2026)\n"
                "Phys. Chem. Chem. Phys. | DOI: 10.1039/D5CP04879F\n"
                + "=" * 60
            )

        for line in banner.splitlines():
            print(line)
            sys.stdout.flush()
            time.sleep(0.05)   # adjust speed (seconds per line)



def _configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(level=level, format="[%(levelname)s] %(message)s")


def _parse_args(args: Optional[list[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="CAVOTF cavity MD workflow runner")
    parser.add_argument("--config", required=True, type=Path, help="Path to input.txt configuration file")
    parser.add_argument("--verbose", action="store_true", help="Enable verbose logging")

    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run", help="Execute the workflow")
    run_parser.set_defaults(command="run")

    validate_parser = subparsers.add_parser("validate", help="Validate configuration and print planned actions")
    validate_parser.set_defaults(command="validate")
    
    extend_parser = subparsers.add_parser("extend", help="Continue an existing workflow from saved midpoint data")
    extend_parser.set_defaults(command="extend")

    return parser.parse_args(args)


def main(argv: Optional[list[str]] = None) -> None:
    _print_banner()
    args = _parse_args(argv)
    _configure_logging(args.verbose)

    try:
        config = load_config(args.config)
    except ConfigError as exc:  # noqa: BLE001
        logging.error("Configuration error: %s", exc)
        raise SystemExit(1) from exc

    try:
        if args.command == "validate":
            validate_workflow(config)
        else:
            run_workflow(config, extend=args.command == "extend")
    except ConfigError as exc:
        logging.error("Configuration error: %s", exc)
        raise SystemExit(1) from exc
    except (OSError, RuntimeError) as exc:
        if config.hpc.execution != "local":
            raise
        logging.error("%s", exc)
        raise SystemExit(1) from exc
    except KeyboardInterrupt:
        if config.hpc.execution != "local":
            raise
        raise SystemExit(130) from None


if __name__ == "__main__":
    main()
