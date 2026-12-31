"""Use EDA host logging without configuring global handlers."""
from typing import Any as _EDAAny
import logging
def get_logger(name: '_EDAAny') -> '_EDAAny':
    return logging.getLogger("eda.reuse_cfd."+name)
