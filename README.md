# GeneticBitArrays.jl
[![DOI](https://zenodo.org/badge/207670056.svg)](https://zenodo.org/badge/latestdoi/207670056)
[![Latest Release](https://img.shields.io/github/release/jangevaare/GeneticBitArrays.jl.svg)](https://github.com/jangevaare/GeneticBitArrays.jl/releases/latest)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/jangevaare/GeneticBitArrays.jl/blob/master/LICENSE)

[![test-lts](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-lts.yml/badge.svg)](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-lts.yml)
[![test-stable](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-stable.yml/badge.svg)](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-stable.yml)
[![test-nightly](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-nightly.yml/badge.svg)](https://github.com/jangevaare/GeneticBitArrays.jl/actions/workflows/test-nightly.yml)
[![codecov.io](http://codecov.io/github/jangevaare/GeneticBitArrays.jl/coverage.svg?branch=master)](http://codecov.io/github/jangevaare/GeneticBitArrays.jl?branch=master)

## Description
Minimal representations of DNA and RNA genetic sequences using `BitArray`s in [Julia](https://julialang.org).

## Installation
The current release can be installed from the Julia REPL with:

```julia
pkg> add GeneticBitArrays
```

The development version (master branch) can be installed with:

```julia
pkg> add GeneticBitArrays#master
```

## Use
Construct sequences from strings or character vectors, including substrings
and views, using [IUPAC codes](https://www.bioinformatics.org/sms/iupac.html).
You can also provide a 4 × n `BitArray`, the internal storage format.

Index with `seq[end]` or `seq[2:4]` and traverse indices with `eachindex(seq)`.
Assign characters or matching sequences with `seq[1] = 'A'` or
`seq[2:3] = seq[1:2]`. Use `copy(seq)` for an independent, editable copy.
Equality and hashing use the sequence content. As with other mutable keys,
avoid changing a sequence while it is in a `Set` or used as a `Dict` key.

## Example
```
julia> x = DNASeq("NVHMDRWABSYCKGT-")

16nt DNA sequence
NVHMDRWABSYCKGT-

julia> x.data

4×16 BitArray{2}:
 1  1  1  1  1  1  1  1  0  0  0  0  0  0  0  0
 1  1  1  1  0  0  0  0  1  1  1  1  0  0  0  0
 1  1  0  0  1  1  0  0  1  1  0  0  1  1  0  0
 1  0  1  0  1  0  1  0  1  0  1  0  1  0  1  0
```

## Notes
* For a full featured package for biological sequences see [BioSequences.jl](https://github.com/BioJulia/BioSequences.jl).
