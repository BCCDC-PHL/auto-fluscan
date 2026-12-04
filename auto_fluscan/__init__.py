"""
auto-fluscan: automation wrapper for the BCCDC-PHL/fluscan-nf pipeline.

Reads run folders of consensus FASTA files or symlinks, builds a fluscan-nf
sample sheet per run, runs fluscan-nf, which picks each isolate's reference
bundle, and collects the results.
"""

__version__ = "v1.3.1"
