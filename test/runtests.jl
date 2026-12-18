# Unit tests that need no Yelmo library or input data: settings and namelist editing.
# The coupled runs are tested with the example drivers (examples/fasthydrology/run_albedo.sh).
using Test
using Kryonomos
using Kryonomos: Settings, settings_from_env, validate, dt_shakti_yr, time_end_shakti_yr, _nml_set

@testset "Kryonomos" begin
    @testset "settings" begin
        s = withenv("DT_SHAKTI_HOURS" => "24", "FROZEN_BED_THRESHOLD" => "none", "OUTPUT_DT_YR" => "0.5",
                    "SHAKTI_SOLVER" => "CUDSS", "K24_A_BASAL" => "0") do
            settings_from_env()
        end
        @test s.dt_shakti_hours == 24.0
        @test dt_shakti_yr(s) == 24.0 * 3600 / SEC_YEAR
        @test time_end_shakti_yr(s) == 5.0 * 86400 / SEC_YEAR
        @test s.frozen_bed_threshold === nothing
        @test s.output_dt_yr == 0.5
        @test s.shakti_solver == "cudss"
        @test !s.basal_rate_factor
        d = withenv(() -> settings_from_env(), "DT_SHAKTI_HOURS" => nothing, "FROZEN_BED_THRESHOLD" => nothing,
                    "OUTPUT_DT_YR" => nothing, "SHAKTI_SOLVER" => nothing, "K24_A_BASAL" => nothing)
        @test d == Settings()
        @test_throws ErrorException validate(Settings(frozen_bed_threshold = -0.01, frozen_bed_hysteresis = 0.05))
        @test_throws ErrorException validate(Settings(shakti_sheet = "foo"))
        @test_throws ErrorException withenv(settings_from_env, "CAVITY_FILLING" => "1")
        settings!(Settings())
        settings!(dt_yelmo_yr = 0.05)
        @test settings().dt_yelmo_yr == 0.05
        @test settings().shakti_sheet == "glads2"
        settings!(Settings())
    end
    @testset "K24 settings" begin
        k = withenv(settings_from_env, "K24_KAPPA" => "mixed_smooth", "K24_UB_HOOK" => "0", "K24_HOLD" => "A, geom",
                    "K24_FROZEN_BED" => "-0.5", "K24_TAU_N" => "10")
        @test k.k24_kappa === :mixed_smooth && !k.k24_ub_hook && k.k24_hold == Set(["A", "geom"])
        @test k.k24_frozen_bed == -0.5 && k.k24_tau_n == 10.0
        d = Settings()
        @test d.k24_kappa === :hard && d.k24_ub_hook && isempty(d.k24_hold) && d.k24_frozen_bed === nothing
        @test d.k24_sliding == "field" && d.k24_friction == "cell" && d.k24_relax_qt == 1.0
        @test_throws ErrorException validate(Settings(k24_kappa = :rock))
        @test_throws ErrorException validate(Settings(k24_hold = Set(["foo"])))
        @test_throws ErrorException validate(Settings(k24_friction = "edges"))
    end
    @testset "Aguamenti settings" begin
        a = withenv(settings_from_env, "AGUAMENTI_SLIDING" => "field", "AGUAMENTI_SPINUP" => "3", "AGUAMENTI_H_W" => "1")
        @test a.aguamenti_sliding == "field" && a.aguamenti_spinup == 3 && a.aguamenti_h_w
        d = Settings()
        @test d.aguamenti_sliding == "none" && d.aguamenti_spinup == 1 && !d.aguamenti_h_w && d.aguamenti_ub_hook
        @test_throws ErrorException validate(Settings(aguamenti_sliding = "faces"))
        @test_throws ErrorException validate(Settings(aguamenti_spinup = 0))
    end
    @testset "namelist editing" begin
        txt = "&yelmo\n restart = 'none'\n dt_min = 0.1\n/\n&ytherm\n method = 'temp'\n/\n"
        t2 = _nml_set(txt, "ytherm", "method", "enth")
        @test occursin(" method = 'enth'", t2) && !occursin("'temp'", t2)
        t3 = _nml_set(t2, "yelmo", "use_restart", true)
        @test occursin(" use_restart = .true.", t3) && occursin("dt_min = 0.1", t3)
        @test_throws ErrorException _nml_set(txt, "ydyn", "beta_q", 0.2)
    end
end
