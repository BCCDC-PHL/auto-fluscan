"""
auto-fluscan: automation wrapper for the BCCDC-PHL/fluscan-nf pipeline.

Reads the per-run summary folders nfflu-results-collector writes (run summary
plus consensus FASTA symlinks), builds a fluscan-nf sample sheet with a
reference bundle per isolate, runs fluscan-nf, and collects the results.
"""

__version__ = "v1.2.0"
