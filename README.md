# SP-PBWT — Sampled and Parallel Positional Burrows-Wheeler Transform

Fast, low-memory C implementations of the Positional Burrows-Wheeler Transform (PBWT): an optimized sequential Durbin PBWT (`linear`), a word-sampled PBWT (`sampled`), and two OpenMP parallel variants (`blockpar`, `stagpar`), supporting BCF/VCF and plain-text BM panels.

## Requirements & Install

- C compiler (GCC or Clang) on a 64-bit UNIX-like system
- OpenMP (`libomp`)
- [HTSlib](https://github.com/samtools/htslib) (for `sp-pbwt-bcf`)

```bash
git clone https://github.com/msgr0/sp-pbwt.git
cd sp-pbwt
# Point LIBOMP and HTSLIB to your installation prefixes if not in the default paths
export LIBOMP=/path/to/libomp
export HTSLIB=/path/to/htslib
make
```

This builds three binaries: `sp-pbwt-bcf` (BCF/VCF input), `sp-pbwt-bm` (BM input), and `gen` (synthetic BM panel generator). A `flake.nix` is also provided for `nix develop`.

## Usage

```bash
./sp-pbwt-bcf MODE FILE [DUMP]
./sp-pbwt-bm  MODE FILE [DUMP]
./sp-pbwt-bcf --help   # or -h (same for sp-pbwt-bm)
```

### Modes & Parameters

| Mode | Description |
|---|---|
| `linear` | Optimized sequential Durbin PBWT (every site) |
| `sampled` | Sampled PBWT (every $w = 64$ sites) |
| `blockpar` | Block-parallel complete PBWT (OpenMP) |
| `stagpar` | Staggered-parallel complete PBWT (OpenMP) |

- **BM I/O suffix (`sp-pbwt-bm`):** append `-syscall` (buffered `pread`, minimal RAM) or `-mmap` (memory-mapped file, faster reads) to any mode above, e.g., `sampled-syscall` or `sampled-mmap`.
- **`DUMP` (optional):** print computed prefix and divergence arrays to `stdout` instead of running in streaming/benchmark mode.
- **`OMP_NUM_THREADS`:** set the number of threads for `blockpar` and `stagpar` (e.g., `OMP_NUM_THREADS=8`).
- **Window size $w$:** fixed at compile time (`#define W 64` in `sp-pbwt.c`) to match a 64-bit machine word (`uint64_t`) so each window fits in one register for single-instruction `XOR`+`CLZ` divergence computation.

## Input & Output Formats

- **BCF / VCF (`sp-pbwt-bcf`):** phased, biallelic SNP panel with no missing genotypes, read via HTSlib (each diploid sample expands to two haplotype rows).
- **BM (`sp-pbwt-bm`):** plain-text ASCII binary matrix with $M$ lines (one haplotype per line) and $N$ characters per line (`0` or `1`, no header, no delimiters, `\n`-terminated).
- **Output (`DUMP`):** one line per emitted column in the form `col:a_0 a_1 ... a_{M-1}|d_0 d_1 ... d_{M-1}`, where `col` is the 0-based site index, `a` is the prefix array, and `d` is the divergence array (Durbin's match-start convention).

## Quick Example

Generate a small synthetic BM panel ($M = 16$ haplotypes, $N = 512$ sites) and run `sp-pbwt-bm`:

```bash
./gen txt 16 512 0.05 > panel.bm

# Streaming execution (prints timing stats to stderr)
./sp-pbwt-bm sampled-syscall panel.bm

# Dump sampled prefix and divergence arrays to stdout
./sp-pbwt-bm sampled-syscall panel.bm DUMP | head -n 3
```

Run on a BCF file:

```bash
./sp-pbwt-bcf sampled panel.bcf
OMP_NUM_THREADS=4 ./sp-pbwt-bcf blockpar panel.bcf
```

## Help Output

```text
$ ./sp-pbwt-bcf --help
Usage: ./sp-pbwt-bcf MODE FILE [DUMP]
       ./sp-pbwt-bcf -h | --help

Compute PBWT prefix and divergence arrays on a BCF/VCF file.
Window size is fixed at compile time (W=64).

Modes:
  linear     Optimized sequential Durbin PBWT (every site)
  sampled    Sampled PBWT (every 64 sites)
  blockpar   Block-parallel complete PBWT (OpenMP)
  stagpar    Staggered-parallel complete PBWT (OpenMP)

Optional arguments:
  DUMP       Print arrays to stdout as col:a...|d...

Environment:
  OMP_NUM_THREADS  Thread count for parallel modes
```

## License & Support

Released under the [MIT License](LICENSE). Please report bugs or ask questions via the [GitHub issue tracker](https://github.com/msgr0/sp-pbwt/issues).
