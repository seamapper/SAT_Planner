"""Application log: errors the app recovers from are written here, not dropped.

Many steps catch an error and carry on (an optional layer fails to draw, a
remembered folder no longer exists). Those handlers call
``log.debug("...", exc_info=True)`` so the traceback is kept in a log file
beside the config file, while the user sees nothing. Warnings and errors
also go to the console.
"""
import logging
import logging.handlers
import os
import sys

LOG_FILENAME = os.path.join(os.path.expanduser("~"), ".sat_planner.log")
_FORMAT = "%(asctime)s %(levelname)s %(name)s.%(funcName)s:%(lineno)d %(message)s"


def setup_logging(path=LOG_FILENAME):
    """Send sat_planner log records to a rotating file and warnings to stderr.

    Safe to call more than once. If the log file cannot be opened, logging
    falls back to the console only.
    """
    logger = logging.getLogger("sat_planner")
    if getattr(logger, "_sat_planner_configured", False):
        return logger
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    formatter = logging.Formatter(_FORMAT)

    try:
        file_handler = logging.handlers.RotatingFileHandler(
            path, maxBytes=1_000_000, backupCount=2, encoding="utf-8", delay=True)
    except OSError:
        file_handler = None
    if file_handler is not None:
        file_handler.setLevel(logging.DEBUG)
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

    console = logging.StreamHandler(sys.stderr)
    console.setLevel(logging.WARNING)
    console.setFormatter(formatter)
    logger.addHandler(console)

    logger._sat_planner_configured = True
    return logger
