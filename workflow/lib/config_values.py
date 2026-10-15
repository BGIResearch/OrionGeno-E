"""Shared scalar coercion and empty-value semantics for workflow configuration."""

from __future__ import annotations

import os
from typing import Any

TRUE_VALUES = {"1", "true", "yes", "y", "on"}


FALSE_VALUES = {"0", "false", "no", "n", "off"}


def _bool_value(value: Any, path: str, errors: list[str]) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in TRUE_VALUES:
            return True
        if normalized in FALSE_VALUES:
            return False
    if value in (0, 1):
        return bool(value)
    errors.append(f"{path} must be a boolean or boolean-like string.")
    return bool(value)


def _coerce_bool(value: Any) -> bool:
    errors: list[str] = []
    return _bool_value(value, "value", errors)


def _is_empty(value: Any) -> bool:
    return value is None or (isinstance(value, str) and value.strip() == "")


def _is_auto(value: Any) -> bool:
    return isinstance(value, str) and value.strip().lower() == "auto"


def _is_remote_path(path: Any) -> bool:
    value = os.fspath(path)
    return "://" in value or value.startswith(("s3:", "gs:"))
