# Library

---

```@meta
CurrentModule = TaylorSeries
```

## Module
```@docs
TaylorSeries
```

## Types

```@docs
Taylor1
HomogeneousPolynomial
TaylorN
AbstractSeries
JetSpace
```

## Functions and methods

```@docs
Taylor1(::Type{T}, ::Int) where {T<:Number}
HomogeneousPolynomial(::Type{T}, ::Int) where {T<:Number}
TaylorN(::Type{T}, ::Int; ::Int=order()) where {T<:Number}
variables!
variables
order
show_params_TaylorN
show_monomials
getcoeff
evaluate
evaluate!
taylor_expand
update!
differentiate
derivative
integrate
gradient
jacobian
jacobian!
jacobianmatrix
hessian
hessian!
hessianmatrix
constant_term
linear_polynomial
nonlinear_polynomial
inverse
inverse_map
abs
norm
isequivalent
isapprox
isless
isfinite
displayBigO
use_show_default
set_taylor1_varname
space
```

## Internals

```@docs
ParamsTaylor1
HomogeneousProductTable
_InternalMutFuncs
generate_tables
_homogeneous_product_table
_init_output_major_product_table!
generate_multiplication_tables
_product_table
_init_product_table!
generate_index_vectors
in_base
make_inverse_dict
set_default_space!
_coeffsHP
_coeffsTN
_adopt
_common_space
_check_same_space
_check_same_space_all
_embed_scalar
numtype
mul!
mul!(::HomogeneousPolynomial, ::HomogeneousPolynomial, ::HomogeneousPolynomial)
mul_scalar!(::HomogeneousPolynomial, ::NumberNotSeries, ::HomogeneousPolynomial, ::HomogeneousPolynomial)
mul!(::Vector{Taylor1{T}}, ::Union{Matrix{T},SparseMatrixCSC{T}},::Vector{Taylor1{T}}) where {T<:Number}
div!
pow!
square
sqr!
accsqr!
sqrt!
exp!
log!
sincos!
tan!
asin!
acos!
atan!
sinhcosh!
tanh!
asinh!
acosh!
atanh!
differentiate!
constant_term!
_isthinzero
_internalmutfunc_call
_dict_unary_ops
_dict_binary_calls
_dict_unary_calls
_dict_binary_ops
_populate_dicts!
_evaluate
_evaluation_order
_evaluate!
_check_series_evaluation
_check_taylorN_evaluation
_defaultsorting
@isonethread
```

## Index

```@index
Pages = ["api.md"]
Order = [:type, :function]
```
