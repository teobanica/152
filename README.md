# Commuting families of Hadamard matrices 4: Fourier deformations

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 40 pages)](152.pdf) · [LaTeX source](152.tex) · [Code and reference files](code152/)

[Hexagon 2612.11661](https://hexagonmath.org/2612.11661v1) · [Zenodo 10.5281/zenodo.25772788](https://doi.org/10.5281/zenodo.25772788)

## Which first-order directions give actual deformations?

At a cyclic Fourier matrix of prime power order, a quadratic test decides whether an infinitesimal deformation can be realized while preserving commutation with the Fourier matrix. When it passes, varying the entry phases along the given direction already works.

Near $F_{27}$ there are four maximal tori, each of dimension 7. Two distinct tori can meet in dimension 5 or 3. [Theorem A](152.pdf#page=2) places every pairwise commuting subset of the local solution set on a single torus.

For cyclic Fourier matrices of orders with at most three distinct prime factors, [local isolation modulo scalars](152.pdf#page=21) is equivalent to squarefreeness.

## Reproducing the calculations

Use Python 3.10 or later with the standard library. Keep Python assertions enabled. The directory called `code4-5-6` in the paper is [code152/](code152/) here.

Start in the repository root.

```sh
cd code152
python3 -B check.py
```

[check.py](code152/check.py) runs eight programs and compares their output with the supplied tables. For a short calculation, run `python3 -B branches.py` on its own. The row for $F_{27}$ in [branches.txt](code152/branches.txt) gives dimensions 7 and 5 before and after dephasing. The last test recovers the reflection counts on the CPU.

### Optional CUDA runs

The CPU checks above work without a GPU. To repeat the GPU calculations, run the following in `code152/` with the NVIDIA CUDA toolkit. The reference device used `sm_86`. Adjust the architecture flag for your GPU.

```sh
nvcc -O3 -std=c++17 -arch=sm_86 reflections.cu -o reflections
./reflections > reflections.cuda.out
```

Compare the numerical results with the archived runs. Device names, timings and build notes may differ.

The reference for [reflections.cu](code152/reflections.cu) is [reflections.txt](code152/reflections.txt).

## Building the paper

Run `pdflatex 152.tex` three times from the repository root to resolve the contents and cross-references. The [computational section](152.pdf#page=39) describes how the programs relate to the proofs.
