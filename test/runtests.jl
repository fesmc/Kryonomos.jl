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
    @testset "namelist editing" begin
        txt = "&yelmo\n restart = 'none'\n dt_min = 0.1\n/\n&ytherm\n method = 'temp'\n/\n"
        t2 = _nml_set(txt, "ytherm", "method", "enth")
        @test occursin(" method = 'enth'", t2) && !occursin("'temp'", t2)
        t3 = _nml_set(t2, "yelmo", "use_restart", true)
        @test occursin(" use_restart = .true.", t3) && occursin("dt_min = 0.1", t3)
        @test_throws ErrorException _nml_set(txt, "ydyn", "beta_q", 0.2)
    end
end
