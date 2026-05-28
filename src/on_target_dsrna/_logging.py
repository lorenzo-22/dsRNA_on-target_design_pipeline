"""Logging configuration using loguru."""
import sys
from loguru import logger


def setup_logging(verbose: bool = False) -> None:
    """Configure loguru: INFO by default, DEBUG if verbose."""
    logger.remove()
    level = "DEBUG" if verbose else "INFO"
    logger.add(
        sys.stderr,
        level=level,
        colorize=True,
        format="<green>{time:HH:mm:ss}</green> | <level>{level: <8}</level> | {message}",
    )
