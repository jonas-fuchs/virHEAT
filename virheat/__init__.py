from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("virheat")
except PackageNotFoundError:
    __version__ = "unknown"
