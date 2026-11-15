# ============================================================================
# Joint Trade-Transport Equilibrium (lean)
#
# A lean, data-driven version of the no-tolls variant of Brockhaus, Hinz &
# Serfaty (2026), "Navigating Shocks: The Ripple Effects of Shipping Route
# Closures", Banque de France WP 1057.
#
# Caliendo-Parro trade with input-output linkages, solved jointly with a
# transport equilibrium: shippers choose a mode, then a path within the mode,
# and path costs rise with link congestion and with global fleet tightness.
# Nothing is priced - no tolls, no rents. Monopoly toll-setting lives only in
# brockhaus_hinz_serfaty_chokepoint_model.jl.
#
# HOW THIS DIFFERS FROM brockhaus_hinz_serfaty_no_tolls_model.jl
# Same economics; three structural changes.
#  1. Generic network. A path is a list of links with cost shares, any number
#     of paths per OD pair and mode, supplied as data - for example the
#     path-size-logit choice sets of a freight network model. Congestion on a
#     link is shared by every path that uses it. No hard-coded chokepoints.
#  2. Baseline as input. Supply bilateral flows, IO coefficients, mode shares
#     and paths; trade deficits and final-demand shares are derived, so the
#     baseline is an exact equilibrium of the model by construction.
#  3. Block solver. Congestion is iterated in an OUTER loop around a full
#     general-equilibrium solve with transport costs held fixed, so path costs
#     are evaluated and the network loaded once per outer iteration rather
#     than ~35 times per wage iteration. That is what scales to big networks.
#
# MODEL, in changes relative to baseline (hats); equation numbers from the paper
#   link freight wedge  f_l  = Xi_l^lambda_l * Psi^(gamma if l in capacity set) * s_l
#   path freight wedge  f_p  = omega0_p + sum_l omega_pl f_l   (link costs add up)
#   cargo iceberg       d_ps = f_p^chi_s                                    (5)
#   route nest          d_ij,sm = [sum_p rho_p d_ps^-etaR]^(-1/etaR)   (14)-(15)
#   mode nest           d_ij,s  = [sum_m mu_ijsm d_ij,sm^-etaM_s]^(-1/etaM_s) (16)-(17)
#   link load           Xi_l = sum_p tons_p kappa_pl / baseline        (6), (19)
#   fleet load          Psi  = sum over capacity links of Xi_l / baseline (7), (20)
#   plus the Caliendo-Parro equilibrium: input-bundle costs, sectoral price
#   indices, gravity shares, expenditure and labour-market clearing.
# rho, mu, omega are baseline shares; s_l and link closures are the experiments.
#
# Run:  julia brockhaus_hinz_serfaty_lean_model.jl     (6-region toy example)
# Use:  include it, then build a baseline from your own data - see Section 5.
#       brockhaus_hinz_serfaty_lean_crosscheck.jl reproduces the no-tolls
#       model's results on its 24-country baseline.
# ============================================================================

using Printf

# ============================================================================
# 1. TYPES AND INPUTS
# ============================================================================

"Elasticities. Vectors are indexed by sector."
Base.@kwdef struct Params
    theta::Vector{Float64}          # trade elasticity
    chi::Vector{Float64}            # freight cost share of delivered price (eq 5)
    etaM::Vector{Float64}           # mode substitution elasticity
    etaR::Float64                   # route substitution elasticity, on the cargo iceberg
    gamma::Float64 = 0.0            # global fleet-capacity elasticity
    tpd::Vector{Float64}            # tons per dollar shipped, for network loads
end

"Links (passages, network edges) that paths are made of."
struct Links
    name::Vector{String}
    lambda::Vector{Float64}         # congestion elasticity; 0 = uncongested
    incap::BitVector                # loads count toward, and are priced by, fleet capacity
end

"Paths packed in compressed form and grouped by (origin, destination, mode)."
struct Paths
    i::Vector{Int}
    j::Vector{Int}
    m::Vector{Int}
    lnrho::Vector{Float64}          # log baseline share within the (i,j,m) group
    omega0::Vector{Float64}         # cost share on no modelled link - never changes
    ptr::Vector{Int}                # links of path p are ptr[p]:ptr[p+1]-1
    link::Vector{Int}
    omega::Vector{Float64}          # the link's share of the path's baseline freight cost
    kappa::Vector{Float64}          # ton-km per ton of path flow on the link
    gptr::Vector{Int}               # paths of group g are gptr[g]:gptr[g+1]-1
end

"An experiment: closed links, and multiplicative shocks to link freight wedges."
Base.@kwdef struct Shock
    closed::Vector{Int} = Int[]
    fhat::Dict{Int,Float64} = Dict{Int,Float64}()
end

const PathRow = Tuple{Int,Int,Int,Float64,Vector{Int},Vector{Float64},Vector{Float64}}

struct PathBuilder
    rows::Vector{PathRow}
end
PathBuilder() = PathBuilder(PathRow[])

"""
    add_path!(pb, i, j, m, share; links, omega, kappa)

Add a path from `i` to `j` by mode `m`, with baseline share `share` among the
(i,j,m) paths. `omega[k]` is link `links[k]`'s share of the path's baseline
freight cost; the remainder `1 - sum(omega)` is cost on no modelled link and
never changes. `kappa[k]` is the ton-km per ton of path flow on that link - its
length, for a physical link. An (i,j,m) with no paths is off-network: its cost
never changes (domestic flows, services, pipelines).
"""
function add_path!(pb::PathBuilder, i, j, m, share; links = Int[], omega = Float64[], kappa = Float64[])
    length(links) == length(omega) == length(kappa) ||
        error("path $i->$j mode $m: links, omega and kappa differ in length")
    push!(pb.rows, (Int(i), Int(j), Int(m), Float64(share),
                    collect(Int, links), collect(Float64, omega), collect(Float64, kappa)))
    return pb
end

"Pack the paths. Returns `(paths, grp)` with `grp[i,j,m]` the group id, or 0 if off-network."
function build_paths(pb::PathBuilder, N::Int, M::Int, nlinks::Int)
    rows = sort(pb.rows, by = r -> (r[1], r[2], r[3]))
    P = length(rows)
    grp = zeros(Int, N, N, M)
    gptr = Int[]
    ii, jj, mm = zeros(Int, P), zeros(Int, P), zeros(Int, P)
    lnrho, omega0 = zeros(P), zeros(P)
    ptr = ones(Int, P + 1)
    link, omega, kappa = Int[], Float64[], Float64[]
    for (p, (i, j, m, sh, l, w, k)) in enumerate(rows)
        sh > 0 || error("path $i->$j mode $m has share $sh; drop zero-share paths")
        all(1 .<= l .<= nlinks) || error("path $i->$j mode $m references an unknown link")
        if grp[i, j, m] == 0
            push!(gptr, p)
            grp[i, j, m] = length(gptr)
        end
        ii[p], jj[p], mm[p] = i, j, m
        lnrho[p] = log(sh)
        omega0[p] = 1 - sum(w; init = 0.0)
        omega0[p] > -1e-9 || error("path $i->$j mode $m: link cost shares sum above one")
        append!(link, l); append!(omega, w); append!(kappa, k)
        ptr[p+1] = ptr[p] + length(l)
    end
    push!(gptr, P + 1)
    for g in 1:length(gptr)-1
        tot = sum(exp, lnrho[gptr[g]:gptr[g+1]-1])
        abs(tot - 1) < 1e-6 || error("paths for (i,j,m) = ($(ii[gptr[g]]),$(jj[gptr[g]]),$(mm[gptr[g]])) have shares summing to $tot")
    end
    return Paths(ii, jj, mm, lnrho, max.(omega0, 0.0), ptr, link, omega, kappa, gptr), grp
end

"""
    build_baseline(Xijs, gVA, gIO, mu, paths, grp, links, par) -> NamedTuple

Baseline equilibrium from data:
  Xijs[i,j,s]   bilateral flows at delivered value, domestic i == j included
  gVA[i,s]      value-added share of gross output
  gIO[i,k,s]    share of sector-s inputs in gross output of sector k in country i
  mu[i,j,s,m]   mode shares, summing to one over m wherever Xijs > 0
Deficits and final-demand shares are derived, not supplied,

  D_j = absorption_j - gross output_j,   alpha_js I_j = X_js - sum_k gIO[j,k,s] Y_jk,

which makes the data an exact equilibrium. A negative derived alpha means the
IO coefficients contradict the flows.
"""
function build_baseline(Xijs, gVA, gIO, mu, paths, grp, links, par)
    N, _, S = size(Xijs); M = size(mu, 4)
    X = dropdims(sum(Xijs, dims = 1), dims = 1)          # expenditure X[j,s]
    Y = dropdims(sum(Xijs, dims = 2), dims = 2)          # gross output Y[i,s]
    pi0 = zeros(N, N, S)
    for j in 1:N, s in 1:S
        X[j, s] > 0 && (pi0[:, j, s] .= Xijs[:, j, s] ./ X[j, s])
    end
    VA = vec(sum(gVA .* Y, dims = 2))
    D = vec(sum(X, dims = 2)) .- vec(sum(Y, dims = 2))
    I = VA .+ D
    afin = [(X[j, s] - sum(gIO[j, k, s] * Y[j, k] for k in 1:S)) / I[j] for j in 1:N, s in 1:S]

    maximum(abs.(gVA .+ dropdims(sum(gIO, dims = 3), dims = 3) .- 1)) < 1e-8 ||
        error("gVA + sum over s of gIO must equal one for every country-sector")
    minimum(afin) > -1e-9 ||
        error("derived final-demand share is negative ($(minimum(afin))): IO coefficients contradict the flows")
    for i in 1:N, j in 1:N, s in 1:S
        Xijs[i, j, s] > 0 && abs(sum(mu[i, j, s, :]) - 1) > 1e-8 &&
            error("mode shares for ($i,$j,$s) sum to $(sum(mu[i, j, s, :]))")
    end

    b = (; N, S, M, Xijs = copy(Xijs), pi0, X, Y, VA, D, I, afin, gVA, gIO, mu, paths, grp, links)
    nL = length(links.name); nP = length(paths.lnrho)
    Xi, Vl, Vm = zeros(nL), zeros(nL), zeros(M)
    load!(Xi, Vl, Vm, b, ones(nP), trues(nP), zeros(length(paths.gptr) - 1, S), ones(N, N, S), Xijs, par)
    Psibar = sum((Xi[l] for l in 1:nL if links.incap[l]); init = 0.0)
    return merge(b, (; Xibar = Xi, Psibar, Vlink = Vl, Vmode = Vm, active = Xi .> 0))
end

# ============================================================================
# 2. TRANSPORT BLOCK
# ============================================================================

"Path freight-wedge changes from link congestion, fleet tightness and shocks."
function path_fhat!(fp, P::Paths, L::Links, Xihat, Psihat, gamma, sfhat)
    capf = Psihat^gamma
    @inbounds for p in eachindex(fp)
        acc = P.omega0[p]
        for q in P.ptr[p]:P.ptr[p+1]-1
            l = P.link[q]
            f = Xihat[l]^L.lambda[l] * sfhat[l]
            L.incap[l] && (f *= capf)
            acc += P.omega[q] * f
        end
        fp[p] = acc
    end
    return fp
end

"""
Route nest (14)-(15) and mode nest (16)-(17). Fills the bilateral composite
change dhat[i,j,s] and the log within-mode composite lndm[g,s]. Both nests are
log-sum-exps, because with a large etaR the powers d^-etaR overflow.
"""
function nests!(dhat, lndm, b, fp, popen, par)
    P = b.paths; etaR = par.etaR
    tm = zeros(b.M)
    @inbounds for i in 1:b.N, j in 1:b.N, s in 1:b.S
        dhat[i, j, s] = 1.0
        b.pi0[i, j, s] > 0 || continue
        cs = par.chi[s]
        for m in 1:b.M
            mu0 = b.mu[i, j, s, m]
            mu0 > 0 || (tm[m] = -Inf; continue)
            g = b.grp[i, j, m]
            ldm = 0.0                                       # off-network: unchanged
            if g > 0
                mx = -Inf
                for p in P.gptr[g]:P.gptr[g+1]-1
                    popen[p] && (mx = max(mx, P.lnrho[p] - etaR * cs * log(fp[p])))
                end
                if isfinite(mx)
                    acc = 0.0
                    for p in P.gptr[g]:P.gptr[g+1]-1
                        popen[p] && (acc += exp(P.lnrho[p] - etaR * cs * log(fp[p]) - mx))
                    end
                    ldm = -(mx + log(acc)) / etaR
                else
                    ldm = Inf                               # every path of the mode closed
                end
                lndm[g, s] = ldm
            end
            tm[m] = isfinite(ldm) ? log(mu0) - par.etaM[s] * ldm : -Inf
        end
        mx = maximum(tm)
        if isfinite(mx)
            acc = 0.0
            for t in tm
                isfinite(t) && (acc += exp(t - mx))
            end
            dhat[i, j, s] = exp(-(mx + log(acc)) / par.etaM[s])
        else
            dhat[i, j, s] = Inf                             # the pair is cut off
        end
    end
end

"Network loads (6)-(7), (19)-(20): link ton-km Xi, value through each link Vl, value by mode Vm."
function load!(Xi, Vl, Vm, b, fp, popen, lndm, dhat, Xijs, par)
    P = b.paths; etaR = par.etaR
    fill!(Xi, 0.0); fill!(Vl, 0.0); fill!(Vm, 0.0)
    @inbounds for i in 1:b.N, j in 1:b.N, s in 1:b.S
        x = Xijs[i, j, s]
        (x > 0 && isfinite(dhat[i, j, s])) || continue
        lds = log(dhat[i, j, s]); cs = par.chi[s]
        for m in 1:b.M
            mu0 = b.mu[i, j, s, m]
            mu0 > 0 || continue
            g = b.grp[i, j, m]
            ldm = g > 0 ? lndm[g, s] : 0.0
            isfinite(ldm) || continue
            xm = x * mu0 * exp(-par.etaM[s] * (ldm - lds))
            Vm[m] += xm
            g > 0 || continue
            for p in P.gptr[g]:P.gptr[g+1]-1
                popen[p] || continue
                xp = xm * exp(P.lnrho[p] - etaR * (cs * log(fp[p]) - ldm))
                tons = xp * par.tpd[s]
                for q in P.ptr[p]:P.ptr[p+1]-1
                    Xi[P.link[q]] += tons * P.kappa[q]
                    Vl[P.link[q]] += xp
                end
            end
        end
    end
end

# ============================================================================
# 3. CALIENDO-PARRO EQUILIBRIUM WITH TRANSPORT COSTS FIXED
# ============================================================================

mutable struct GEState
    what::Vector{Float64}
    Phat::Matrix{Float64}
    chat::Matrix{Float64}
    pinew::Array{Float64,3}
    Y::Matrix{Float64}
    X::Matrix{Float64}
    I::Vector{Float64}
    step::Float64
end
GEState(b) = GEState(ones(b.N), ones(b.N, b.S), ones(b.N, b.S), copy(b.pi0),
                     copy(b.Y), copy(b.X), copy(b.I), 0.25)

"Input-bundle costs and sectoral price indices, given wages and transport costs."
function prices!(st, b, dhat, theta; maxiter = 400, tol = 1e-13)
    @inbounds for _ in 1:maxiter
        for i in 1:b.N, k in 1:b.S
            acc = b.gVA[i, k] * log(st.what[i])
            for s in 1:b.S
                acc += b.gIO[i, k, s] * log(st.Phat[i, s])
            end
            st.chat[i, k] = exp(acc)
        end
        err = 0.0
        for j in 1:b.N, s in 1:b.S
            th = theta[s]; acc = 0.0; src = false
            for i in 1:b.N
                p = b.pi0[i, j, s]
                p > 0 || continue
                src = true
                isfinite(dhat[i, j, s]) && (acc += p * (st.chat[i, s] * dhat[i, j, s])^(-th))
            end
            src || continue
            new = acc > 0 ? acc^(-1 / th) : 1e10            # every source cut off
            err = max(err, abs(log(new) - log(st.Phat[j, s])))
            st.Phat[j, s] = new
        end
        err < tol && return
    end
end

"Expenditure and gross output given labour income LI: X = gIO'Y + alpha I, Y = pi X."
function expenditure!(st, b, LI; maxiter = 3000, tol = 1e-13)
    st.I .= LI .+ b.D
    Ynew = similar(st.Y)
    scale = sum(abs, st.I) / (b.N * b.S)
    for _ in 1:maxiter
        demand!(st.X, b, st.Y, st.I)
        fill!(Ynew, 0.0)
        @inbounds for s in 1:b.S, j in 1:b.N
            x = st.X[j, s]
            for i in 1:b.N
                Ynew[i, s] += st.pinew[i, j, s] * x
            end
        end
        err = maximum(abs.(Ynew .- st.Y)) / scale
        st.Y .= Ynew
        err < tol && break
    end
    demand!(st.X, b, st.Y, st.I)
end

function demand!(X, b, Y, I)
    @inbounds for j in 1:b.N, s in 1:b.S
        acc = b.afin[j, s] * I[j]
        for k in 1:b.S
            acc += b.gIO[j, k, s] * Y[j, k]
        end
        X[j, s] = acc
    end
end

"""
Caliendo-Parro equilibrium in changes with `dhat` held fixed. Wages adjust to
excess labour demand with an adaptive step; deficits stay fixed in levels and
world value added is the numeraire. Warm-starts from `st`; returns iterations.
"""
function solve_ge!(st, b, dhat, par; tol = 1e-10, maxiter = 3000)
    errp = Inf
    for it in 1:maxiter
        prices!(st, b, dhat, par.theta)
        @inbounds for i in 1:b.N, j in 1:b.N, s in 1:b.S
            p = b.pi0[i, j, s]
            st.pinew[i, j, s] = p > 0 && isfinite(dhat[i, j, s]) ?
                p * (st.chat[i, s] * dhat[i, j, s] / st.Phat[j, s])^(-par.theta[s]) : 0.0
        end
        LI = st.what .* b.VA
        expenditure!(st, b, LI)
        ED = vec(sum(b.gVA .* st.Y, dims = 2)) .- LI
        err = maximum(abs.(ED ./ LI))
        err < tol && return it
        it > 1 && (st.step = err < errp ? min(1.1 * st.step, 0.9) : max(0.5 * st.step, 0.02))
        errp = err
        st.what .*= 1 .+ st.step .* ED ./ LI
        st.what .*= sum(b.VA) / sum(st.what .* b.VA)
    end
    @warn "GE did not converge in $maxiter iterations"
    return maxiter
end

# ============================================================================
# 4. JOINT SOLVER
# ============================================================================

"""
    solve_joint(b, shock, par; congestion = true, tol = 1e-9) -> NamedTuple

Joint trade-transport equilibrium. Outer loop on link congestion Xi and fleet
tightness Psi; inside, a full GE solve with the transport costs they imply.
Each outer iteration evaluates path costs once and loads the network once.

Congestion feeds back on itself (a congested link sheds traffic, which
decongests it), with a loop gain near etaR * chi * lambda * (1 - path share)
that exceeds one for high-freight-share cargo. Each link therefore has its own
step size, halved whenever its residual changes sign.

`congestion = false` holds Xi and Psi at baseline: the shock and the route and
mode substitution it triggers, without congestion feedback.
"""
function solve_joint(b, sh::Shock, par::Params; congestion = true, tol = 1e-9, maxouter = 1000)
    P = b.paths; L = b.links; nL = length(L.name); nP = length(P.lnrho)
    sfhat = ones(nL)
    for (l, f) in sh.fhat
        sfhat[l] = f
    end
    lopen = trues(nL); lopen[sh.closed] .= false
    popen = BitVector([all(lopen[P.link[q]] for q in P.ptr[p]:P.ptr[p+1]-1) for p in 1:nP])
    feeds = [b.active[l] && lopen[l] && L.lambda[l] > 0 for l in 1:nL]
    capon = congestion && par.gamma > 0 && b.Psibar > 0

    Xihat, Psihat = ones(nL), 1.0
    step, steppsi = fill(0.5, nL), 0.5
    rprev, rprevpsi = zeros(nL), 0.0
    fp = ones(nP); dhat = ones(b.N, b.N, b.S); lndm = zeros(length(P.gptr) - 1, b.S)
    Xi, Vl, Vm = zeros(nL), zeros(nL), zeros(b.M)
    st = GEState(b); Xnew = similar(b.Xijs)
    outer = 0; geiters = 0; resid = Inf

    damped(x, r, step, rprev) = (step = r * rprev < 0 ? max(step / 2, 0.01) :
                                        r * rprev > 0 ? min(1.2 * step, 1.0) : step;
                                 (x * exp(step * r), step))
    for k in 1:maxouter
        outer = k
        path_fhat!(fp, P, L, Xihat, Psihat, par.gamma, sfhat)
        nests!(dhat, lndm, b, fp, popen, par)
        geiters += solve_ge!(st, b, dhat, par; tol = tol)
        @inbounds for i in 1:b.N, j in 1:b.N, s in 1:b.S
            Xnew[i, j, s] = st.pinew[i, j, s] * st.X[j, s]
        end
        load!(Xi, Vl, Vm, b, fp, popen, lndm, dhat, Xnew, par)
        congestion || (resid = 0.0; break)

        resid = 0.0
        for l in 1:nL
            feeds[l] || continue
            r = log(max(Xi[l] / b.Xibar[l], 1e-3)) - log(Xihat[l])
            resid = max(resid, abs(r))
            Xihat[l], step[l] = damped(Xihat[l], r, step[l], rprev[l])
            rprev[l] = r
        end
        if capon
            r = log(max(sum((Xi[l] for l in 1:nL if L.incap[l]); init = 0.0) / b.Psibar, 1e-3)) - log(Psihat)
            resid = max(resid, abs(r))
            Psihat, steppsi = damped(Psihat, r, steppsi, rprevpsi)
            rprevpsi = r
        end
        resid < tol && break
    end
    resid < tol || @warn "transport equilibrium did not converge (residual $resid)"

    Pfin = vec(exp.(sum(b.afin .* log.(st.Phat), dims = 2)))
    What = (st.I ./ b.I) ./ Pfin
    world = (sum(st.I) / sum(b.I)) / exp(sum(b.I ./ sum(b.I) .* log.(Pfin)))
    Psi_new = sum((Xi[l] for l in 1:nL if L.incap[l]); init = 0.0)
    return (; dW = 100 .* (What .- 1), Wworld = 100 * (world - 1),
            what = copy(st.what), Phat = copy(st.Phat), dhat, lndm, fp, popen,
            pinew = copy(st.pinew), X = copy(st.X), Y = copy(st.Y), I = copy(st.I),
            Xihat = [b.Xibar[l] > 0 ? Xi[l] / b.Xibar[l] : 1.0 for l in 1:nL],
            Psihat = b.Psibar > 0 ? Psi_new / b.Psibar : 1.0,
            Vlink = copy(Vl), Vmode = copy(Vm),
            outer, geiters, converged = resid < tol, resid)
end

# ============================================================================
# 5. EXAMPLE: SIX REGIONS, ONE CANAL, ONE STRAIT
# ============================================================================
#
# West and East trade through a Canal or around the Cape; the Gulf sits behind
# a Strait with no alternative to the East; South trades round the Cape. All
# sea paths share the Open sea link, which carries no congestion of its own but
# is priced by fleet tightness. To use your own data, replace this function:
# build `Links`, add one `add_path!` per path, and pass flows, IO coefficients
# and mode shares to `build_baseline`.

function example_baseline()
    names = ["West-1", "West-2", "East-1", "East-2", "Gulf", "South"]
    side = [:W, :W, :E, :E, :G, :S]
    xy = [0.0 0.0; 1.0 0.6; 10.0 0.0; 11.0 1.0; 6.0 -1.0; 4.0 -6.0]   # thousand km
    N, S, M = 6, 3, 2                    # sectors bulk, manufactures, services; modes sea, other
    par = Params(theta = [8.0, 5.0, 4.0], chi = [0.25, 0.03, 0.0], etaM = [3.0, 2.0, 2.44],
                 etaR = 350.0, gamma = 0.44, tpd = [5.0, 0.3, 0.0])
    links = Links(["Canal", "Cape", "Strait", "Open sea"], [0.135, 0.135, 0.135, 0.0], trues(4))
    CANAL, CAPE, STRAIT, SEA = 1, 2, 3, 4

    function seapaths(a, c)              # (share, links, cost shares, km per link)
        a == c && return [(1.0, [SEA], [1.0], [1500.0])]
        pr = Set([a, c])
        pr == Set([:W, :E]) && return [(0.85, [CANAL, SEA], [0.25, 0.75], [200.0, 15000.0]),
                                        (0.15, [CAPE, SEA], [0.35, 0.65], [6000.0, 15000.0])]
        pr == Set([:G, :W]) && return [(0.85, [STRAIT, CANAL, SEA], [0.10, 0.20, 0.70], [500.0, 200.0, 9000.0]),
                                        (0.15, [STRAIT, CAPE, SEA], [0.08, 0.32, 0.60], [500.0, 6000.0, 9000.0])]
        pr == Set([:G, :E]) && return [(1.0, [STRAIT, SEA], [0.15, 0.85], [500.0, 7000.0])]
        pr == Set([:G, :S]) && return [(1.0, [STRAIT, SEA], [0.10, 0.90], [500.0, 8000.0])]
        pr == Set([:S, :E]) && return [(1.0, [CAPE, SEA], [0.20, 0.80], [1500.0, 10000.0])]
        return [(1.0, [SEA], [1.0], [9000.0])]                         # South-West
    end

    seashare = [0.9, 0.7, 0.0]
    mu = zeros(N, N, S, M)
    pb = PathBuilder()
    for i in 1:N, j in 1:N
        for s in 1:S
            mu[i, j, s, 1] = i == j ? 0.0 : seashare[s]
            mu[i, j, s, 2] = 1 - mu[i, j, s, 1]
        end
        i == j && continue
        for (sh, l, w, k) in seapaths(side[i], side[j])
            add_path!(pb, i, j, 1, sh; links = l, omega = w, kappa = k)
        end
    end
    paths, grp = build_paths(pb, N, M, length(links.name))

    # trade data: gravity sourcing shares, then the levels system solved once so
    # that the example flows are an exact equilibrium
    A = ones(N, S); A[5, 1] = 25.0; A[6, 1] = 6.0; A[3:4, 2] .= 3.0
    dom = [0.6, 0.6, 0.9]
    pi0 = zeros(N, N, S)
    for j in 1:N, s in 1:S
        w = [i == j ? 0.0 : A[i, s] / hypot(xy[i, 1] - xy[j, 1], xy[i, 2] - xy[j, 2]) for i in 1:N]
        pi0[:, j, s] .= (1 - dom[s]) .* w ./ sum(w)
        pi0[j, j, s] = dom[s]
    end
    gVA = repeat([0.45 0.35 0.60], N, 1)
    pat = [0.30 0.10 0.60; 0.25 0.35 0.40; 0.05 0.15 0.80]    # input mix, rows = using sector
    gIO = [(1 - gVA[i, k]) * pat[k, s] for i in 1:N, k in 1:S, s in 1:S]
    afin = repeat([0.10 0.30 0.60], N, 1)
    Y = ones(N, S); X = zeros(N, S)
    for _ in 1:10_000
        demand!(X, (; N, S, afin, gIO), Y, vec(sum(gVA .* Y, dims = 2)))
        Ynew = [sum(pi0[i, j, s] * X[j, s] for j in 1:N) for i in 1:N, s in 1:S]
        Ynew .*= 10.0 / sum(gVA .* Ynew)                     # world value added $10tn
        done = maximum(abs.(Ynew .- Y)) < 1e-14
        Y = Ynew
        done && break
    end
    demand!(X, (; N, S, afin, gIO), Y, vec(sum(gVA .* Y, dims = 2)))
    Xijs = [pi0[i, j, s] * X[j, s] for i in 1:N, j in 1:N, s in 1:S]

    return build_baseline(Xijs, gVA, gIO, mu, paths, grp, links, par), par, names
end

function main()
    println("="^72)
    println("Joint trade-transport equilibrium (lean) - six-region example")
    println("="^72)
    b, par, names = example_baseline()
    L = b.links
    @printf("%d regions x %d sectors x %d modes; %d links, %d paths in %d (i,j,mode) groups\n",
            b.N, b.S, b.M, length(L.name), length(b.paths.lnrho), length(b.paths.gptr) - 1)
    @printf("derived deficits max |D| = %.1e; derived final-demand shares in [%.3f, %.3f]\n",
            maximum(abs.(b.D)), minimum(b.afin), maximum(b.afin))

    r0 = solve_joint(b, Shock(), par)
    @printf("null shock: max |what-1| = %.1e, max |dW| = %.1e  (must be ~0)\n",
            maximum(abs.(r0.what .- 1)), maximum(abs.(r0.dW)))

    runs = [("Canal closed", "Canal shut", Shock(closed = [1]), true),
            ("Canal closed, no congestion", "no congestion", Shock(closed = [1]), false),
            ("Strait freight x1.5", "Strait x1.5", Shock(fhat = Dict(3 => 1.5)), true)]
    res = []
    for (lab, _, sh, cong) in runs
        t = @elapsed r = solve_joint(b, sh, par; congestion = cong)
        push!(res, r)
        @printf("%-30s %3d outer iterations, %5d GE iterations, %5.2f s\n", lab, r.outer, r.geiters, t)
    end

    println("\nChange in real income (%)")
    @printf("%-12s", ""); foreach(r -> @printf("%16s", r[2]), runs); println()
    for i in 1:b.N
        @printf("%-12s", names[i]); foreach(r -> @printf("%16.3f", r.dW[i]), res); println()
    end
    @printf("%-12s", "World"); foreach(r -> @printf("%16.3f", r.Wworld), res); println()

    println("\nValue carried through each link (% change)")
    for l in eachindex(L.name)
        @printf("%-12s", L.name[l])
        foreach(r -> @printf("%16.1f", 100 * (r.Vlink[l] / b.Vlink[l] - 1)), res); println()
    end

    rc, rn = res[1], res[2]
    @printf("\nGulf->East bulk never uses the Canal, yet its transport cost rises %.3f%% when\n",
            100 * (rc.dhat[5, 3, 1] - 1))
    @printf("the Canal closes (%.3f%% without congestion): rerouted cargo congests the Cape and\n",
            100 * (rn.dhat[5, 3, 1] - 1))
    @printf("tightens the fleet (Psi %+.2f%%), which prices every sea link.\n", 100 * (rc.Psihat - 1))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
