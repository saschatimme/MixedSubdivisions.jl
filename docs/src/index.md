# Introduction

[MixedSubdivisions.jl](https://github.com/saschatimme/MixedSubdivisions.jl)
is a package for computing a (fine) mixed subdivision and the [mixed volume](https://en.wikipedia.org/wiki/Mixed_volume) of lattice polytopes.
The mixed volume of lattice polytopes arising as Newton polytopes of a polynomial system
gives an upper bound of the number of solutions of the system. This is the celebrated
[BKK-Theorem](https://en.wikipedia.org/wiki/Bernstein–Kushnirenko_theorem).
A (fine) mixed subdivision can be used to efficiently solve sparse polynomial systems as
first described in [A Polyhedral Method for Solving Sparse Polynomial Systems](https://www.jstor.org/stable/2153370)
by Huber and Sturmfels.

There are many algorithms for computing mixed volumes and mixed subdivisions. This implementation
is based on the tropical homotopy continuation algorithm by Anders Jensen described in [arXiv:1601.02818](https://arxiv.org/abs/1601.02818).

## Installation

The package can be installed via the Julia package manager
```julia
pkg> add MixedSubdivisions
```

## Short introduction

We support polynomial input through the [DynamicPolynomials](https://github.com/JuliaAlgebra/DynamicPolynomials.jl) package.
```julia
using DynamicPolynomials, MixedSubdivisions

@polyvar x y;
# create two polynomials
f = y^2 + x * y + x + 1;
g = x^2 + x * y + y + 1;

# mixed volume
mixed_volume([f, g])
```
```
4
```

Alternatively we can pass the supports directly to [`mixed_volume`](@ref).
```julia
A = support([f, g])
```
```
2-element Vector{Matrix{Int64}}:
 [1 0 1 0; 1 2 0 0]
 [2 1 0 0; 0 1 1 0]
```
```julia
mixed_volume(A)
```
```
4
```

Now let's compute the mixed cells with respect to a given lifting.

```julia
w₁ = [2, 0, 0, 0];
w₂ = [8, 4, 3, 0];
mixed_cells(A, [w₁, w₂])
```
```
2-element Vector{MixedCell}:
 MixedCell:
 • volume → 3
 • indices → [(2, 3), (4, 2)]
 • normal → [-2.6666666666666665, -1.3333333333333333]
 • is_fine → true
 • β → [-2.6666666666666665, 0.0]
 MixedCell:
 • volume → 1
 • indices → [(3, 1), (1, 2)]
 • normal → [-6.0, -2.0]
 • is_fine → true
 • β → [-6.0, -4.0]
```

Now let's compare that to another lifting.
```julia
v₁ = [1, 0, 0, 0];
v₂ = [8, 4, 3, 0];
mixed_cells(A, [v₁, v₂])
```
```
3-element Vector{MixedCell}:
 MixedCell:
 • volume → 2
 • indices → [(2, 1), (4, 2)]
 • normal → [-2.5, -1.5]
 • is_fine → true
 • β → [-3.0, 0.0]
 MixedCell:
 • volume → 1
 • indices → [(3, 1), (2, 4)]
 • normal → [-3.0, -1.0]
 • is_fine → true
 • β → [-3.0, 0.0]
 MixedCell:
 • volume → 1
 • indices → [(3, 1), (1, 2)]
 • normal → [-5.0, -1.0]
 • is_fine → true
 • β → [-5.0, -2.0]
```

If you don't want to wait until all mixed cells are computed you can also use [`MixedCellIterator`](@ref):
```julia
for cell in MixedCellIterator(A, [v₁, v₂])
    println(cell)
end
```
```
MixedCell:
 • volume → 2
 • indices → [(2, 1), (4, 2)]
 • normal → [-2.5, -1.5]
 • is_fine → true
 • β → [-3.0, 0.0]
MixedCell:
 • volume → 1
 • indices → [(3, 1), (2, 4)]
 • normal → [-3.0, -1.0]
 • is_fine → true
 • β → [-3.0, 0.0]
MixedCell:
 • volume → 1
 • indices → [(3, 1), (1, 2)]
 • normal → [-5.0, -1.0]
 • is_fine → true
 • β → [-5.0, -2.0]
```

To generate a random integer lifting that induces a fine mixed subdivision, use [`fine_mixed_cells`](@ref). You can pass an `rng` for reproducibility, and `balance = true` to tighten heights of support columns that never appear as active cell vertices without changing the induced cells:

```julia
using Random

cells, lift = fine_mixed_cells(A; rng = MersenneTwister(1));
cells
```
```
2-element Vector{MixedCell}:
 MixedCell:
 • volume → 2
 • indices → [(2, 1), (4, 1)]
 • normal → [-354.5, -1995.5]
 • is_fine → true
 • β → [-2072.0, -1823.0]
 MixedCell:
 • volume → 2
 • indices → [(4, 1), (1, 4)]
 • normal → [-354.5, -1217.5]
 • is_fine → true
 • β → [-1294.0, -1823.0]
```
```julia
lift
```
```
2-element Vector{Vector{Int64}}:
 [278, 1919, 746, -1294]
 [-1114, 590, 1212, -1823]
```
```julia
_, balanced_lift = fine_mixed_cells(A; rng = MersenneTwister(1), balance = true);
balanced_lift
```
```
2-element Vector{Vector{Int64}}:
 [278, 1919, -161, -1294]
 [-1114, 590, 951, -1823]
```

## Refining a lifting

If you already have a non-generic lifting `u` (for example from a tropical valuation or scaling) whose mixed subdivision contains ties (`is_fine == false`), [`fine_refinement`](@ref) computes a fine refinement of that subdivision together with an integer lifting `M * u + r` inducing it. Every cell of `u` that is already fine is preserved:

```julia
u₁ = [0, 0, 0, 0];
u₂ = [1, 0, 0, 0];
rcells, rlift = fine_refinement(A, [u₁, u₂]; rng = MersenneTwister(1));
rcells
```
```
3-element Vector{MixedCell}:
 MixedCell:
 • volume → 2
 • indices → [(2, 1), (4, 2)]
 • normal → [-386.0, -2027.0]
 • is_fine → true
 • β → [-2135.0, -1823.0]
 MixedCell:
 • volume → 1
 • indices → [(3, 1), (2, 4)]
 • normal → [-2881.0, 468.0]
 • is_fine → true
 • β → [-2135.0, -1823.0]
 MixedCell:
 • volume → 1
 • indices → [(3, 1), (1, 2)]
 • normal → [-2882.0, 468.0]
 • is_fine → true
 • β → [-2136.0, -1824.0]
```
```julia
rlift
```
```
2-element Vector{Vector{Int64}}:
 [278, 1919, 746, -1294]
 [3940, 590, 1212, -1823]
```

## Multithreading and early stopping

[`mixed_volume`](@ref), [`mixed_cells`](@ref), [`fine_mixed_cells`](@ref), and [`fine_refinement`](@ref) all accept a `threads` keyword when Julia is started with multiple threads (e.g., `julia -t 4`). Pass `threads = true` to use all available threads, or a positive integer such as `threads = 4` to cap the number of worker tasks.

[`mixed_volume`](@ref), [`fine_mixed_cells`](@ref), and [`fine_refinement`](@ref) also accept `max_volume` to abort traversal early and return `nothing` as soon as the accumulated mixed volume exceeds the given bound:

```julia
mixed_volume(A; max_volume = 3)
```
```
nothing
```
```julia
mixed_volume(A; max_volume = 4)
```
```
4
```

## Integer precision and overflow

As of v2.0, `Int64` is the primary integer interface across MixedSubdivisions.jl (replacing the `Int32` interface of v1.x):

* [`support`](@ref) returns `Vector{Matrix{Int64}}` by default (pass an explicit integer type `T` to override).
* [`fine_mixed_cells`](@ref) and [`fine_refinement`](@ref) return liftings as `Vector{Vector{Int64}}`.
* [`mixed_cells`](@ref), [`MixedCellIterator`](@ref), and [`fine_refinement`](@ref) accept full `Int64` liftings (any integer vector whose entries fit in `Int64`, excluding `typemin(Int64)`).

Internally, all cell-exchange and cone-inequality computations use exact integer arithmetic with dynamic precision widening:

* Traversers keep circuit tables in `Int32` with `Int64` dot products whenever all entries stay within safe overflow bounds, preserving the speed of 32-bit tables on typical problems.
* For large `Int64` liftings (such as multiscale systems or `M * w + r` refinements) or cells with large circuit entries, the traverser automatically widens to `Int64` circuit tables and `Int128` dot products, with exact `BigInt` fallbacks during initial circuit verification and `balance = true` non-vertex tightening.

Support exponents are stored internally as `Int32` (so exponent coordinates must fit in `Int32`). When exact integer arithmetic overflows:

* [`mixed_volume`](@ref) and [`mixed_cells`](@ref) throw an `OverflowError` ([`MixedCellIterator`](@ref) throws `InexactError` on out-of-range inputs and `OverflowError` on traversal overflow).
* [`fine_mixed_cells`](@ref) and [`fine_refinement`](@ref) catch `Int64` lifting overflows and numerical singularities and return `nothing`.

## API

```@docs
mixed_volume
mixed_cells
fine_mixed_cells
fine_refinement
MixedCell
volume
normal
indices
is_fine
MixedCellIterator
support
```
