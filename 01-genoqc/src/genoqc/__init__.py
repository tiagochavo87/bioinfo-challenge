"""GenoQC: controle de qualidade e composição de genomas/sequências nucleotídicas."""
__version__ = "0.1.0"

from .metrics import assembly_stats, sequence_stats, sliding_windows  # noqa: E402,F401
