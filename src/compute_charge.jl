export compute_charge!, compute_charge

"""
    compute_charge!(s)

Integrate the velocity-complete `ft` pencil into `s.poisson.density`. Despite
the historical name, this computes particle density `n`, not charge `1-n`.
Call `transposexv!` first if `fn` has changed. No MPI reduction or replicated
2D array is required: all velocities belong to each local spatial cell.
"""
function compute_charge!(s::Vlasov)
    f = parent(s.ft)
    n = parent(s.poisson.density)
    dv = s.mesh.dx3 * s.mesh.dx4
    fill!(n, 0)
    for l in axes(f, 4), k in axes(f, 3), j in axes(f, 2), i in axes(f, 1)
        n[i, j] += real(f[i, j, k, l]) * dv
    end
    s.poisson.density
end

"""Return a copy of the distributed density after integrating the current `ft`."""
compute_charge(s::Vlasov) = copy(compute_charge!(s))
