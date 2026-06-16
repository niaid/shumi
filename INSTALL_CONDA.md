# Installing shumi with conda

```bash
conda create -n shumi-install \
  -c conda-forge -c bioconda \
  --strict-channel-priority \
  python=3.10 \
  pip \
  biopython \
  h5py \
  matplotlib \
  numpy \
  scipy \
  pysam \
  pyyaml \
  tqdm \
  "samtools>=1.16" \
  seqkit \
  pbsim3 \
  pbccs

conda activate shumi
python -m pip install --no-deps -e .
```

Notes:

- `pbccs` provides the PacBio `ccs` command and is generally Linux-only. On
  macOS, omit `pbccs`; shumi can still run through PBSIM subread generation, but
  PacBio CCS read generation will be skipped.
- If conda cannot solve or install `pbccs`, create the environment without it
  and provide `ccs` separately with a cluster module or PacBio install. The
  executable must be named `ccs` and be available on `PATH`.
- `pbsim3` should provide a `pbsim` executable and PBSIM model files. shumi
  searches common conda install locations for these model files.
- `python -m pip install --no-deps -e .` installs the local shumi checkout
  without letting pip replace conda-installed compiled dependencies.

## Minimal environment without external sequencing tools

Use this if you only need `populate`, `umi`, `pcr`, and `genericseq`. This minimal environment is suitable for running `shumi` on a personal, non-Linux computer.

```bash
conda create -n shumi-min \
  -c conda-forge -c bioconda \
  --strict-channel-priority \
  python=3.10 \
  pip \
  biopython \
  h5py \
  matplotlib \
  numpy \
  scipy \
  pysam \
  pyyaml \
  tqdm

conda activate shumi-min
python -m pip install --no-deps -e .
```

## Verify the environment

Run these after activating the environment.

```bash
which python
python -c "import shumi; print(shumi.__version__)"

which samtools
samtools --version | head -n 1

which seqkit
seqkit version

which pbsim
pbsim --version

which ccs
ccs --version

python -c "import pysam; print('pysam', pysam.__version__); print('pysam samtools', pysam.__samtools_version__)"
```

For a proper conda install, `which samtools` should point to the binary inside the active
environment, for example:

```text
$CONDA_PREFIX/bin/samtools
```
