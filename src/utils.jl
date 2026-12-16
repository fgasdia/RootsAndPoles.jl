"""
    dedupe!(v; tol=1e-9, digits=toldigits(tol))
    dedupe!(roots, poles; tol=1e-9, digits=toldigits(tol))

Modify `v` in place, retaining only unique values up to the specified number of `digits`
after the decimal place.
"""
dedupe!(v; tol=1e-9, digits=toldigits(tol)) = unique!(x -> round(x; digits) + zero(x), v)
function dedupe!(roots, poles; tol=1e-9, digits=toldigits(tol))
    dedupe!(roots; digits)
    dedupe!(poles; digits)
end

"""
    toldigits(tol)

Return 1 less digit after the decimal place than the tolerance `tol`.

For example, `toldigits(1e-9) == 8`.
"""
toldigits(tol) = -round(Int, log10(tol), RoundDown) - 1
