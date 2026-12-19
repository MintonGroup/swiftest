The LLVM Flang CI job installs micromamba from its conda-forge package, checked against conda-forge's sha256, instead of
the standalone binary of ``mamba-org/micromamba-releases``, which was regenerated under the same tag and failed the
job's checksum.
