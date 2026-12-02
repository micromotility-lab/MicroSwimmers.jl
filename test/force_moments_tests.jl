@testset "force_moments_tests.jl / axisym_parameters.jl" begin
    MS = MicroSwimmers
    ex, ez = SVector(1.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)

    # Hand-built moments of a set of regularised point forces, so the far-field expansion can be
    # checked against the exact flow they generate.
    function point_moments(ys, fs, ε; mu=1.0)
        F = sum(fs); M = zeros(3, 3); Q = zeros(3, 3, 3); O = zeros(3, 3, 3, 3)
        for (y, f) in zip(ys, fs), j in 1:3, k in 1:3
            M[j, k] += f[j] * y[k]
            for l in 1:3
                Q[j, k, l] += f[j] * y[k] * y[l]
                for m in 1:3; O[j, k, l, m] += f[j] * y[k] * y[l] * y[m]; end
            end
        end
        MS.MultipoleMoments(F, SMatrix{3,3}(M), Q, O, ε^2 * F, mu)
    end
    # Cortez blob, the same one RegStokeslet uses
    reg_stokeslet(x, f, ε) = (r2 = dot(x, x); ((r2 + 2ε^2) * f + dot(f, x) * x) / sqrt(r2 + ε^2)^3)
    exact_flow(x, ys, fs, ε; mu=1.0) = sum(reg_stokeslet(x - y, f, ε) for (y, f) in zip(ys, fs)) / (8π * mu)

    function swimmer(; orientation=MicroSwimmers.I3, location=zero(SVector{3,Float64}))
        body = Part(EllipsoidBody(1.0, 1.0, 1.0), 213, 917; eps=0.1)
        f = Part(PlanarFlagellum(10.0, 0.0, 0.6, 0.5, π/2, 2π, 2π, 0.0), 23, 127;
                 eps=0.1, location=[1.0, 0.0, 0.0])
        MicroSwimmer([body, f]; orientation=orientation, location=location)
    end

    @testset "far-field expansion gains one power of r per order" begin
        rng = MersenneTwister(7)
        ys = [0.3 * randn(rng, SVector{3,Float64}) for _ in 1:20]
        fs = [randn(rng, SVector{3,Float64}) for _ in 1:20]
        ε = 0.1
        m = point_moments(ys, fs, ε)
        dirs = [normalize(randn(rng, SVector{3,Float64})) for _ in 1:50]
        truncation_error(R, order) = maximum(dirs) do n
            x = R * n
            approx = order == 1 ? MS.stokes_green(x, m.F) / 8π : farfield(m, x; order=order)
            norm(exact_flow(x, ys, fs, ε) - approx)
        end
        for order in 1:4
            # the order-n truncation leaves an O(r^-(n+1)) remainder
            ratio = truncation_error(10.0, order) / truncation_error(20.0, order)
            @test ratio > 0.75 * 2.0^(order + 1)
        end
        @test truncation_error(20.0, 4) < truncation_error(20.0, 3) < truncation_error(20.0, 2) < truncation_error(20.0, 1)
    end

    @testset "regularisation footprint is the ε² source dipole" begin
        # Forces clustered far tighter than the blob, so at third order the footprint dominates
        # the geometric quadrupole and leaving it out is the larger error.
        rng = MersenneTwister(3)
        ys = [1e-3 * randn(rng, SVector{3,Float64}) for _ in 1:10]
        fs = [randn(rng, SVector{3,Float64}) for _ in 1:10]
        ε = 0.3
        m = point_moments(ys, fs, ε)
        x = SVector(6.0, -4.0, 5.0)
        err(reg) = norm(exact_flow(x, ys, fs, ε) - farfield(m, x; order=3, reg=reg))
        @test err(true) < err(false) / 20
    end

    @testset "multi_moments agrees with the force and torque aggregators" begin
        prob = SwimmingProblem(swimmer())
        solve_problem!(prob)
        F, T = total_force_and_torque(prob)
        m = multi_moments(prob, zero(SVector{3,Float64}))
        M = m.M
        @test m.F ≈ F atol=1e-10
        # torque about the origin is the antisymmetric part of the first moment
        @test SVector(M[3, 2] - M[2, 3], M[1, 3] - M[3, 1], M[2, 1] - M[1, 2]) ≈ T atol=1e-10
        # shifting the expansion point moves the first moment by F x0ᵀ
        x0 = SVector(0.3, -0.2, 0.5)
        @test multi_moments(prob, x0).M ≈ M - m.F * x0' atol=1e-10
        @test m.mu == prob.mu
    end

    @testset "multi_moments on a Nystrom discretisation" begin
        # Tangential squirmer: neutral, so no stresslet, and its far field is an axisymmetric
        # source dipole about ẑ.
        a, N = 1.0, 250
        disc = NystromDiscretisation(N)
        disc.force_pts .= fibonacci_ellipsoid(a, a, a, N)
        disc.velocity .= [dot(p, ez) * p - ez for p in disc.force_pts]
        set_eps!(disc, 0.18)
        part = Part(EllipsoidBody(a, a, a), disc, Frame(zero(SVector{3,Float64}), SMatrix{3,3,Float64,9}(I)))
        ms = MicroSwimmer([part])
        prob = SwimmingProblem(ms)
        solve_problem!(prob)
        m = multi_moments(prob, zero(SVector{3,Float64}))
        @test m.F ≈ total_force_and_torque(prob)[1] atol=1e-10

        s, nonaxi2, nonaxi3 = singularity_strengths(ms; d=ez, prob=prob)
        @test all(isfinite, s)
        @test abs(s[1]) < 0.05 * abs(s[2])      # stresslet negligible beside the source dipole
        @test nonaxi3 < 0.05
    end

    @testset "axisymmetric fit of a force dipole" begin
        L, μ = 0.7, 1.0
        for d in (ex, normalize(SVector(1.0, -2.0, 0.5)))
            # pusher: equal and opposite forces along d at ±L d is a pure force dipole of
            # strength 2L, and its second moment vanishes identically
            m = point_moments([L * d, -L * d], [d, -d], 0.0; mu=μ)
            c = MS.exact_axi(m, d)
            @test c.α ≈ 2L / (8π * μ) rtol=1e-8
            @test c.nonaxi2 < 1e-8
            @test (c.β, c.γ, c.τ) == (0.0, 0.0, 0.0)
            @test c.nonaxi3 == 0.0               # zero field: 0, not 0/0
        end
        # the same pair pushing sideways is not axisymmetric about d
        e2 = normalize(cross(ex, SVector(0.0, 1.0, 1.0)))
        m = point_moments([L * ex, -L * ex], [e2, -e2], 0.0; mu=μ)
        @test MS.exact_axi(m, ex).nonaxi2 > 0.5
    end

    @testset "singularity_strengths" begin
        s0, na2, na3 = singularity_strengths(swimmer())
        @test all(isfinite, (s0..., na2, na3))
        # The axis defaults to the swimmer's own, so a rigid rotation changes nothing — up to the
        # fixed Fibonacci sample sphere in exact_axi, which a rotated field lands on differently.
        # That costs ~1e-4 relative; the solve itself is exactly covariant.
        R = rotation_matrix(normalize([1.0, 1.0, 0.0]), 0.7)
        s1, nb2, nb3 = singularity_strengths(swimmer(orientation=R))
        @test s1 ≈ s0 rtol=1e-3
        @test nb2 ≈ na2 rtol=1e-3
        @test nb3 ≈ na3 rtol=1e-3

        # a passive body exerts no force: strengths are 0 and nothing is NaN
        passive = MicroSwimmer([Part(EllipsoidBody(2.0, 1.0, 1.0), 200, 900; eps=0.1)])
        s, n2, n3 = singularity_strengths(passive)
        @test all(iszero, s)
        @test (n2, n3) == (0.0, 0.0)
    end

    function ellipsoid_swimmer(a, b, c; kwargs...)
        # eps far below node spacing, to approach the singular-Stokeslet Bretherton value
        MicroSwimmer([Part(EllipsoidBody(a, b, c), 213, 879; eps=1e-5)]; kwargs...)
    end

    @testset "axisym_shape_parameter matches the spheroid Bretherton value" begin
        for a in (0.5, 2.0, 4.0)
            r = axisym_shape_parameter(ellipsoid_swimmer(a, 1.0, 1.0))
            @test r.B ≈ (a^2 - 1) / (a^2 + 1) atol=1e-2
            @test r.err < 2e-2
        end
        # a triaxial body has no single Bretherton parameter, and the fit error says so
        @test axisym_shape_parameter(ellipsoid_swimmer(1.0, 2.0, 3.0)).err > 0.05
    end

    @testset "body_mobility_tensor leaves the swimmer's pose alone" begin
        R = rotation_matrix(normalize([0.0, 1.0, 1.0]), 0.4)
        x0 = SVector(1.0, -2.0, 0.5)
        ms = ellipsoid_swimmer(2.0, 1.0, 1.0; orientation=R, location=x0)
        body_mobility_tensor(ms)
        @test ms.frame.location == x0
        @test ms.frame.orientation ≈ R
    end
end
