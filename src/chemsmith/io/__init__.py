"""CDXML serialization and parsing I/O."""

from .cdxml_reader import read_cdxml_molecules
from .cdxml_writer import scene_to_cdxml_text, write_cdxml

read_cdxml = read_cdxml_molecules

__all__ = ["scene_to_cdxml_text", "write_cdxml", "read_cdxml", "read_cdxml_molecules"]
