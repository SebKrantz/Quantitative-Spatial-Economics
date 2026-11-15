# ============================================================================
# Cross-check: brockhaus_hinz_serfaty_lean_model.jl against
# brockhaus_hinz_serfaty_no_tolls_model.jl on the no-tolls model's stylized
# 24-country x 8-sector baseline.
#
# The two files solve the same equations with different iteration schemes
# (congestion inside the wage loop vs. in an outer loop around a full GE
# solve), so they must reach the same fixed point. The no-tolls baseline maps
# onto the lean inputs exactly: each of its eight sea routes becomes one link,
# each (pair, route) with positive share one single-link path whose ton-km
# weight is the route distance, and air and other modes are off-network,
# since nothing in the no-tolls scenarios changes their costs.
#
# Run with:  julia brockhaus_hinz_serfaty_lean_crosscheck.jl
# ============================================================================

using Printf

# The no-tolls model is a script. Load only its definitions - everything
# before "# 8. MAIN" - so that its scenarios and figures do not run.
module NT
    const SRC = joinpath(@__DIR__, "brockhaus_hinz_serfaty_no_tolls_model.jl")
    include_string(NT, String(split(read(SRC, String), "# 8. MAIN")[1]), SRC)
end

module Lean
    include(joinpath(@__DIR__, "brockhaus_hinz_serfaty_lean_model.jl"))
end

check(label, ok) = (@printf("  [%s] %s\n", ok ? " OK " : "FAIL", label); ok)
checkv(label, v, tol) = (@printf("  [%s] %-52s %.2e (tol %.0e)\n", v < tol ? " OK " : "FAIL", label, v, tol); v < tol)

println("="^78)
println("Lean joint trade-transport model vs. the no-tolls BHS model")
println("="^78)

nb = NT.build_baseline(verbose = false)
N, S, M, R = NT.NC, NT.NS, NT.NM, NT.NR

# ---- the no-tolls baseline in lean form ------------------------------------
links = Lean.Links(copy(NT.ROUTE_NAME), fill(NT.LAMBDA[1], R), trues(R))
pb = Lean.PathBuilder()
for i in 1:N, j in 1:N
    any(nb.mu[i, j, s, 1] > 0 for s in 1:S) || continue
    for r in 1:R
        sh = nb.rho[i, j, 1, 1, r]
        sh > 0 && Lean.add_path!(pb, i, j, 1, sh; links = [r], omega = [1.0],
                                 kappa = [nb.distroute[i, j, 1, r]])
    end
end
paths, grp = Lean.build_paths(pb, N, M, R)
par = Lean.Params(theta = copy(NT.THETA), chi = copy(NT.CHI), etaM = copy(NT.ETA_M),
                  etaR = NT.ETA_R_REF, gamma = NT.GAMMA_G[1], tpd = copy(NT.TPD))
gVA = repeat(NT.GAMMA_VA', N, 1)
lb = Lean.build_baseline(nb.Xijs, gVA, nb.gIO, nb.mu, paths, grp, links, par)
@printf("%d countries x %d sectors; %d paths in %d groups over %d links\n",
        N, S, length(paths.lnrho), length(paths.gptr) - 1, R)

println("\n--- the lean baseline recovers what the no-tolls model assumed ---")
all_ok = true
all_ok &= checkv("derived deficits (no-tolls model has none)", maximum(abs.(lb.D)) / sum(lb.VA), 1e-9)
all_ok &= checkv("derived final-demand shares = ALPHA_FIN", maximum(abs.(lb.afin .- NT.ALPHA_FIN')), 1e-8)
all_ok &= checkv("baseline link loads = route loads", maximum(abs.(lb.Xibar ./ nb.Xibar[1, :] .- 1)), 1e-10)

# ---- identity tests --------------------------------------------------------
println("\n--- identities ---")
r0 = Lean.solve_joint(lb, Lean.Shock(), par; tol = 1e-11)
all_ok &= checkv("null shock: max |what - 1|", maximum(abs.(r0.what .- 1)), 1e-9)
all_ok &= checkv("null shock: max |dW|", maximum(abs.(r0.dW)), 1e-7)

# with congestion off, closing a route renormalises the survivors exactly:
# lndm = -log(sum of surviving baseline shares) / etaR, whatever chi is
rc = Lean.solve_joint(lb, Lean.Shock(closed = [1, 5]), par; congestion = false, tol = 1e-11)
err = 0.0
for g in 1:length(paths.gptr)-1, s in 1:S
    ps = paths.gptr[g]:paths.gptr[g+1]-1
    keep = sum(exp(paths.lnrho[p]) for p in ps if rc.popen[p]; init = 0.0)
    keep > 0 || continue
    nb.mu[paths.i[first(ps)], paths.j[first(ps)], s, 1] > 0 || continue
    global err = max(err, abs(rc.lndm[g, s] + log(keep) / par.etaR))
end
all_ok &= checkv("closure without congestion: closed-form route nest", err, 1e-12)

parchi0 = Lean.Params(theta = par.theta, chi = zeros(S), etaM = par.etaM,
                      etaR = par.etaR, gamma = par.gamma, tpd = par.tpd)
rz = Lean.solve_joint(lb, Lean.Shock(fhat = Dict(1 => 1.5, 5 => 1.5)), parchi0; tol = 1e-11)
all_ok &= checkv("chi = 0: a freight premium has no effect", maximum(abs.(rz.dW)), 1e-7)

Ymc = [sum(rc.pinew[i, j, s] * rc.X[j, s] for j in 1:N) for i in 1:N, s in 1:S]
all_ok &= checkv("goods market clears in the counterfactual", maximum(abs.(Ymc .- rc.Y)) / maximum(rc.Y), 1e-9)

# ---- the four no-tolls scenarios ------------------------------------------
println("\n--- same scenarios, both solvers ---")
scen = [("Red Sea closed",  Lean.Shock(closed = [1, 5]),                         NT.shock_red_sea()),
        ("Suez x1.5",       Lean.Shock(fhat = Dict(1 => 1.5, 5 => 1.5)),         NT.shock_suez_premium(1.5)),
        ("Hormuz x1.5",     Lean.Shock(fhat = Dict(r => 1.5 for r in 5:8)),      NT.shock_hormuz_premium(1.5)),
        ("Panama x1.5",     Lean.Shock(fhat = Dict(2 => 1.5, 6 => 1.5)),         NT.shock_panama_premium(1.5))]
@printf("\n%-16s %10s %10s %12s %12s %12s %9s\n", "scenario", "t old (s)", "t lean(s)",
        "outer iters", "max|ddW| pp", "world dW %", "flows")
for (lab, lsh, nsh) in scen
    tn = @elapsed rn = NT.solve_counterfactual(nb, nsh; etaR = NT.ETA_R_REF, tol = 1e-11)
    tl = @elapsed rl = Lean.solve_joint(lb, lsh, par; tol = 1e-11)
    ddw = maximum(abs.(rl.dW .- rn.dW))
    dfl = maximum(abs.(rl.Vlink ./ rn.route_flow .- 1)[rn.route_flow .> 0])
    @printf("%-16s %10.2f %10.2f %12d %12.1e %12.4f %9.1e\n",
            lab, tn, tl, rl.outer, ddw, rl.Wworld, dfl)
    global all_ok &= ddw < 1e-6 && dfl < 1e-6 && abs(rl.Wworld - rn.Wworld) < 1e-6
end
println()
check("all four scenarios agree to 1e-6 (welfare pp, route flows, world welfare)", all_ok)
println("\nThe 'outer iters' column is how many times the lean solver evaluated path")
println("costs and loaded the network. The no-tolls model does that about 35 times per")
println("wage iteration - ~2,100 times for the Red Sea closure at its default tolerance.")
all_ok || exit(1)
