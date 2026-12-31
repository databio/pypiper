"""Minimal AttMapEcho replacement for backwards compatibility.

Deprecated: declare config with Section classes and pm.load_config().
EchoDict will be removed in pypiper 0.17.
"""

import warnings
from typing import Any

__all__ = ["EchoDict"]

_NEW_STYLE = (
    "Declare config with Section classes and pm.load_config() instead; "
    "see the pypiper 0.16.0 changelog."
)


class EchoDict(dict):
    """Dict with attribute access and echo-on-missing-key behavior.

    This is a minimal shim to maintain compatibility with pipelines
    that use pm.config.tools.samtools style access. Reading a setting
    this way warns, and an echoed missing key warns louder.

    For new code, use Section classes and pm.load_config().
    """

    def __getattr__(self, key: str) -> Any:
        if key.startswith("_"):
            raise AttributeError(key)
        try:
            val = self[key]
        except KeyError:
            warnings.warn(
                f"Config key '{key}' is not set, so pypiper used the text "
                f"'{key}' in its place. This fallback will be removed in "
                f"pypiper 0.17. {_NEW_STYLE}",
                FutureWarning,
                stacklevel=2,
            )
            return key  # echo: return the key name
        if isinstance(val, dict):
            if not isinstance(val, EchoDict):
                val = EchoDict(val)
                self[key] = val
            return val
        warnings.warn(
            f"Reading config key '{key}' as an attribute is deprecated and "
            f"will be removed in pypiper 0.17. {_NEW_STYLE}",
            DeprecationWarning,
            stacklevel=2,
        )
        return val

    def __setattr__(self, key: str, value: Any) -> None:
        if key.startswith("_"):
            super().__setattr__(key, value)
        else:
            self[key] = value

    def __delattr__(self, key: str) -> None:
        try:
            del self[key]
        except KeyError:
            raise AttributeError(key)
