from ._plugin import extract
from ._formats_and_types import (
    ConduitIntensityTable, ConduitIntensityFormat,
    ConduitIntensityDirectoryFormat,
    ConduitCountTable, ConduitCountFormat,
    ConduitCountDirectoryFormat,
    ConduitTaxonomyTable, ConduitTaxonomyFormat,
    ConduitTaxonomyDirectoryFormat)
from . import _version
__version__ = _version.get_versions()['version']

# Load metadata from package.meta.ini at runtime
from importlib.resources import files
from configparser import ConfigParser

_cfg = ConfigParser()
with files(__package__).joinpath("package_meta.ini").open(
        "rt", encoding="utf-8") as f:
    _cfg.read_file(f)
_meta = _cfg["meta"]

# Expose variables for callers
PROJECT_NAME = _meta["project_name"]
PLUGIN_NAME = _meta["plugin_name"]
PACKAGE_NAME = _meta["package_name"]
DESCRIPTION = _meta["description"]
LONG_DESCRIPTION = _meta["long_description"]
LICENSE = _meta["license"]
AUTHOR = _meta["author"]
EMAIL = _meta["email"]
URL = _meta["url"]
CITATIONS_FNAME = _meta["citations_fname"]

__all__ = [
    "extract",
    "ConduitIntensityTable", "ConduitIntensityFormat",
    "ConduitIntensityDirectoryFormat",
    "ConduitCountTable", "ConduitCountFormat", "ConduitCountDirectoryFormat",
    "ConduitTaxonomyTable", "ConduitTaxonomyFormat",
    "ConduitTaxonomyDirectoryFormat", "PROJECT_NAME", "PLUGIN_NAME",
    "PACKAGE_NAME", "DESCRIPTION", "LONG_DESCRIPTION",
    "LICENSE", "AUTHOR", "EMAIL", "URL", "CITATIONS_FNAME", "__version__",
]
