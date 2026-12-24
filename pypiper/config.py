"""Strict, declared pipeline configuration.

A pipeline lists the config keys it expects as annotated class attributes.
The values come from the pipeline's YAML config file, or are set by the
pipeline at run time. Two calls do the checking:

- `load()` reads a section of the config file and rejects any key the
  pipeline does not declare.
- `validate()` runs once setup is done and fails if a required key was
  never set, by the file or by the pipeline.

A key with no default is required: it must hold a value other than None.
A key with a default may stay as it is.

    from pypiper import Section, ToolParams

    class Tools(Section):
        samtools: str
        bowtie2: str

    class Parameters(Section):
        samtools: ToolParams

    class Resources(Section):
        genome_index: str
        blacklist: str | None = None

    tools = Tools.load(pm.config["tools"], "tools")
    param = Parameters.load(pm.config["parameters"], "parameters")
    res = Resources.load(pm.config["resources"], "resources")
    res.genome_index = args.genome_index
    for section in (tools, param, res):
        section.validate()

    tools.samtools          # the path from the config file
    param.samtools.params   # the flags from the config file
"""

from typing import Any, Self, get_type_hints

__all__ = ["ConfigError", "Section", "ToolParams"]


class ConfigError(Exception):
    """A pipeline's config does not match what the pipeline declares."""


class _UnsetKey(ConfigError, AttributeError):
    """A declared key was read before it was set. hasattr() sees it as absent."""


def unset_keys(sections: list["Section"]) -> list[str]:
    """Return the dotted names of required keys that are not set in the sections."""
    return [key for section in sections for key in section._unset(section._where)]


class Section:
    """Base for one section of a pipeline config.

    Subclasses declare keys as annotated class attributes. A key annotated
    with another Section is loaded from the nested mapping under that key.
    """

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        for name, default in vars(cls).items():
            if not name.startswith("_") and isinstance(default, (list, dict, set)):
                raise TypeError(
                    f"{cls.__name__}.{name}: a default cannot be a {type(default).__name__}"
                )

    def __init__(self, **values: Any) -> None:
        object.__setattr__(self, "_where", type(self).__name__)
        for name, value in values.items():
            setattr(self, name, value)

    @classmethod
    def _keys(cls) -> dict[str, Any]:
        return {k: v for k, v in get_type_hints(cls).items() if not k.startswith("_")}

    @classmethod
    def load(cls, data: dict | None, where: str = "config") -> Self:
        """Build the section from a mapping read from the config file.

        Args:
            data: The mapping for this section. Keys it lacks stay unset.
            where: Name of this section, used in error messages.

        Raises:
            ConfigError: If the mapping has a key the section does not declare.
        """
        if data is not None and not isinstance(data, dict):
            raise ConfigError(f"{where}: expected a mapping, got {type(data).__name__}")
        data = dict(data or {})
        keys = cls._keys()
        if unknown := sorted(str(k) for k in data.keys() - keys.keys()):
            raise ConfigError(f"{where}: unknown keys: {', '.join(unknown)}")
        section = cls()
        object.__setattr__(section, "_where", where)
        for name, value in data.items():
            hint = keys[name]
            if isinstance(hint, type) and issubclass(hint, Section):
                value = hint.load(value, f"{where}.{name}")
            setattr(section, name, value)
        return section

    def validate(self) -> None:
        """Fail if any required key, here or in a nested section, is not set."""
        if unset := unset_keys([self]):
            raise ConfigError("config keys not set: " + ", ".join(unset))

    def _unset(self, where: str) -> list[str]:
        unset = []
        for name in self._keys():
            value = getattr(self, name, None)
            if value is None and not hasattr(type(self), name):
                unset.append(f"{where}.{name}")
            elif isinstance(value, Section):
                unset.extend(value._unset(f"{where}.{name}"))
        return unset

    def __getattr__(self, name: str) -> Any:
        # Reached only when the key has no value and no default.
        if not name.startswith("_") and name in type(self)._keys():
            raise _UnsetKey(f"{self._where}.{name} is not set")
        raise AttributeError(f"{type(self).__name__} has no config key '{name}'")

    def __setattr__(self, name: str, value: Any) -> None:
        if name not in type(self)._keys():
            raise AttributeError(f"{type(self).__name__} has no config key '{name}'")
        object.__setattr__(self, name, value)

    def items(self) -> list[tuple[str, Any]]:
        """Return (key, value) pairs for the keys that are set, like a dict."""
        return [(name, getattr(self, name)) for name in self._keys() if hasattr(self, name)]

    def __repr__(self) -> str:
        body = ", ".join(f"{k}={v!r}" for k, v in self.items())
        return f"{type(self).__name__}({body})"


class ToolParams(Section):
    """One tool's command-line flags, from a `{params: "..."}` mapping."""

    params: str
