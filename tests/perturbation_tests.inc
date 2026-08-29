// Direct-native and amide-to-thioether perturbation tests.
void test_native_perturbation_initialization(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "PRO", "ALA", "GLY", "ALA"],
      "cyclization": {"type": "none"},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 8,
      "mode": "native_perturbation",
      "perturbation": {"native_pdb": "unused.pdb"}
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::Rng rng(99);
    cc::State state = cc::initialize_state(core, rng);
    state.omega[1] = deg2rad_test(160.0);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;

    const fs::path pdb_path = fs::temp_directory_path() / "cyclicchamp_native_perturbation_unit.pdb";
    cc::write_pdb(coordinates, model, pdb_path);
    cfg.perturbation.native_pdb = pdb_path.string();
    cc::NativeReference native_ref = cc::build_native_reference(cfg, model, core);
    fs::remove(pdb_path);
    check_close(cc::candidate_native_rmsd(coordinates, native_ref), 0.0, 1e-3,
                "native RMSD should be zero up to PDB coordinate precision");

    cc::State native_state = cc::native_state_from_reference(native_ref, core);
    for (int r = 0; r < core.n_res; ++r) {
        if (r > 0) {
            check_angle_close(native_state.phi[static_cast<std::size_t>(r)],
                              state.phi[static_cast<std::size_t>(r)], 2e-3,
                              "native internal phi extraction");
            check_angle_close(native_state.omega[static_cast<std::size_t>(r)],
                              state.omega[static_cast<std::size_t>(r)], 2e-3,
                              "native internal omega extraction");
        }
        if (r < core.n_res - 1) {
            check_angle_close(native_state.psi[static_cast<std::size_t>(r)],
                              state.psi[static_cast<std::size_t>(r)], 2e-3,
                              "native internal psi extraction");
        }
    }

    cc::Rng perturb_rng(123);
    cc::State perturbed = cc::initialize_perturbed_state(native_state, core, 10.0, perturb_rng);
    for (int r = 0; r < core.n_res; ++r) {
        check_angle_close(perturbed.omega[static_cast<std::size_t>(r)],
                          native_state.omega[static_cast<std::size_t>(r)], 1e-14,
                          "native omega should not be randomly perturbed");
        check(std::abs(cc::wrap_angle(perturbed.phi[static_cast<std::size_t>(r)] -
                                      native_state.phi[static_cast<std::size_t>(r)])) <= deg2rad_test(10.0) + 1e-14,
              "phi perturbation should stay inside configured radius");
        check(std::abs(cc::wrap_angle(perturbed.psi[static_cast<std::size_t>(r)] -
                                      native_state.psi[static_cast<std::size_t>(r)])) <= deg2rad_test(10.0) + 1e-14,
              "psi perturbation should stay inside configured radius");
    }

    const cc::OmegaClamp trans_clamp = cc::clamp_omega_to_allowed(deg2rad_test(160.0), false, false);
    check_angle_close(trans_clamp.omega, cc::kPi - deg2rad_test(5.0), 1e-14, "ordinary omega should clamp to trans bound");
    const cc::OmegaClamp nsub_clamp = cc::clamp_omega_to_allowed(deg2rad_test(30.0), true, false);
    check_angle_close(nsub_clamp.omega, deg2rad_test(20.0), 1e-14, "N-methyl omega should clamp to nearest cis bound");

    cc::Rng unconstrained_rng(4242);
    bool moved_toward_trans = false;
    bool moved_away_from_trans = false;
    for (int trial = 0; trial < 100; ++trial) {
        const cc::State proposed = cc::propose_state_move(
            native_state, core, 0, unconstrained_rng,
            cc::RamaProposalPolicy::ScoreOnly, cc::OmegaProposalPolicy::Unconstrained);
        const double delta = cc::wrap_angle(proposed.omega[1] - native_state.omega[1]);
        check(std::abs(delta) <= core.schedule.omega_threshold.front() + 1e-14,
              "unconstrained native omega must use the scheduled proposal radius");
        check(std::abs(cc::wrap_angle(proposed.omega[1] - cc::kPi)) > deg2rad_test(5.0),
              "unconstrained native omega must not snap to the trans bound");
        moved_toward_trans = moved_toward_trans || delta > 1e-12;
        moved_away_from_trans = moved_away_from_trans || delta < -1e-12;
    }
    check(moved_toward_trans && moved_away_from_trans,
          "unconstrained native omega proposals must move in both directions");
}

void test_native_perturbation_score_only_rama(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "GLY", "ALA", "GLY", "ALA", "GLY",
                   "ALA", "GLU", "PRO", "ALA", "GLY", "ALA"],
      "cyclization": {"type": "none"},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1,
      "mode": "native_perturbation",
      "perturbation": {"native_pdb": "unused.pdb"}
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::Rng state_rng(2026);
    cc::State state = cc::initialize_state(core, state_rng);

    constexpr int residue8 = 7;
    state.phi[residue8] = deg2rad_test(-107.12203895531769);
    state.psi[residue8] = deg2rad_test(-38.5746485144192);
    check(!cc::rama_allowed(state.phi[residue8], state.psi[residue8], core, residue8),
          "GLU8 native test pair should be outside the prepro allowed map");

    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;
    const fs::path pdb_path = fs::temp_directory_path() / "cyclicchamp_native_score_only_rama.pdb";
    cc::write_pdb(coordinates, model, pdb_path);
    cfg.perturbation.native_pdb = pdb_path.string();
    cc::NativeReference native_ref = cc::build_native_reference(cfg, model, core);
    fs::remove(pdb_path);
    cc::State extracted = cc::native_state_from_reference(native_ref, core);

    for (int r = 0; r < core.n_res; ++r) {
        if (r > 0) {
            check_angle_close(extracted.phi[static_cast<std::size_t>(r)],
                              state.phi[static_cast<std::size_t>(r)], 2e-3,
                              "12-residue native phi roundtrip");
            check_angle_close(extracted.omega[static_cast<std::size_t>(r)],
                              state.omega[static_cast<std::size_t>(r)], 2e-3,
                              "12-residue native omega roundtrip");
        }
        if (r < core.n_res - 1) {
            check_angle_close(extracted.psi[static_cast<std::size_t>(r)],
                              state.psi[static_cast<std::size_t>(r)], 2e-3,
                              "12-residue native psi roundtrip");
        }
    }
    check(extracted.psi[residue8] < 0.0, "residue 8 native psi should retain its negative sign");
    check(!cc::rama_allowed(extracted.phi[residue8], extracted.psi[residue8], core, residue8),
          "native extraction must not project GLU8 into the prepro allowed map");

    const std::vector<double> by_residue = cc::rama_score_by_residue(extracted, core);
    const double rama_total = cc::rama_score_state(extracted, core);
    check(std::isfinite(rama_total), "out-of-map native Rama score should be finite");
    check_close(std::accumulate(by_residue.begin(), by_residue.end(), 0.0),
                rama_total, 1e-10, "out-of-map per-residue Rama score sum");

    cc::Rng perturb_rng(123);
    const cc::State perturbed = cc::initialize_perturbed_state(extracted, core, 10.0, perturb_rng);
    bool residue8_perturbed = false;
    for (int r = 0; r < core.n_res; ++r) {
        const std::size_t idx = static_cast<std::size_t>(r);
        check(std::abs(cc::wrap_angle(perturbed.phi[idx] - extracted.phi[idx])) <=
                  deg2rad_test(10.0) + 1e-14,
              "score-only initial phi perturbation radius");
        check(std::abs(cc::wrap_angle(perturbed.psi[idx] - extracted.psi[idx])) <=
                  deg2rad_test(10.0) + 1e-14,
              "score-only initial psi perturbation radius");
        check_angle_close(perturbed.omega[idx], extracted.omega[idx], 1e-14,
                          "score-only initial perturbation must preserve omega");
        if (r == residue8) {
            residue8_perturbed = std::abs(cc::wrap_angle(perturbed.phi[idx] - extracted.phi[idx])) > 1e-12 ||
                                 std::abs(cc::wrap_angle(perturbed.psi[idx] - extracted.psi[idx])) > 1e-12;
        }
    }
    check(residue8_perturbed, "out-of-map GLU8 should receive its initial phi/psi perturbation");

    cc::Rng proposal_rng(456);
    const cc::State proposed = cc::propose_state_move(
        extracted, core, 0, proposal_rng, cc::RamaProposalPolicy::ScoreOnly);
    check(std::abs(cc::wrap_angle(proposed.phi[residue8] - extracted.phi[residue8])) > 1e-12 ||
              std::abs(cc::wrap_angle(proposed.psi[residue8] - extracted.psi[residue8])) > 1e-12,
          "score-only SA should move out-of-map GLU8 phi/psi");
    check(!cc::rama_allowed(proposed.phi[residue8], proposed.psi[residue8], core, residue8),
          "score-only SA must not silently project GLU8 into the allowed map");
    check(std::isfinite(cc::rama_score_state(proposed, core)),
          "score-only SA proposal should retain a finite Rama score");

    cc::Rng ordinary_state_rng(789);
    const cc::State ordinary = cc::initialize_state(core, ordinary_state_rng);
    cc::Rng ordinary_proposal_rng(987);
    const cc::State ordinary_proposed = cc::propose_state_move(ordinary, core, 0, ordinary_proposal_rng);
    for (int r = 0; r < core.n_res; ++r) {
        check(cc::rama_allowed(ordinary_proposed.phi[static_cast<std::size_t>(r)],
                               ordinary_proposed.psi[static_cast<std::size_t>(r)], core, r),
              "ordinary SA proposals must remain Rama allowed");
        check(std::abs(cc::wrap_angle(ordinary_proposed.omega[static_cast<std::size_t>(r)] -
                                      ordinary_proposed.omega_target[static_cast<std::size_t>(r)])) <=
                  ordinary_proposed.omega_bound[static_cast<std::size_t>(r)] + 1e-14,
              "ordinary SA omega proposals must remain bounded");
    }

    cc::Scores criterion_scores;
    criterion_scores.rama = rama_total;
    cc::Runtime criterion_core = core;
    criterion_core.criteria.cyc = std::numeric_limits<double>::infinity();
    criterion_core.criteria.rep = std::numeric_limits<double>::infinity();
    criterion_core.criteria.rama = rama_total - 1e-6;
    criterion_core.criteria.hbond_count = 0;
    criterion_core.criteria.oversat = std::numeric_limits<double>::infinity();
    criterion_core.criteria.disulfide = std::numeric_limits<double>::infinity();
    const std::vector<std::string> failures = cc::failed_criteria(criterion_scores, criterion_core);
    check(std::find(failures.begin(), failures.end(), "rama") != failures.end(),
          "Rama criterion should still reject a high-energy score-only state");
}

void test_perturbation_scoring_and_criteria(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "PRO", "ALA", "GLY", "ALA"],
      "cyclization": {"type": "none"},
      "criteria": {"hbond_count": 0},
      "weights": {"hbond": 0, "rama": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 4,
      "mode": "native_perturbation",
      "perturbation": {"native_pdb": "native.pdb", "rmsd":{"weight":100,"maximum":1.0}}
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Config energy_cfg = cfg;
    cc::Runtime energy_core = cc::build_runtime(model, energy_cfg, asset_dir);
    check_close(energy_core.schedule.t0, cfg.weights.rep * cfg.schedule.t0_coeff_rep * model.n_res, 1e-12,
                "energy runtime t0 should not include RMSD contribution");
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    const double expected_t0 = cfg.weights.rep * cfg.schedule.t0_coeff_rep * model.n_res;
    check_close(core.schedule.t0, expected_t0, 1e-12,
                "perturbation runtime t0 should not include RMSD contribution");
    core.criteria.rep = std::numeric_limits<double>::infinity();
    core.criteria.disulfide = std::numeric_limits<double>::infinity();
    cc::Rng rng(321);
    cc::State state = cc::initialize_state(core, rng);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    const double rmsd = 0.5;
    cc::Scores scores = cc::score_backbone(coordinates, state, geom, core, cfg.ramp0);
    const double backbone_total = scores.total;
    scores = cc::add_rmsd_score(scores, rmsd, cfg.perturbation.rmsd->weight);
    check_close(scores.total, backbone_total + 100.0 * rmsd, 1e-9,
                "perturbation total should add RMSD to the common backbone score");
    check(std::isfinite(scores.rama) && std::isfinite(scores.hbond),
          "perturbation scoring should evaluate the common Rama and hbond objectives");
    check(cc::satisfies_criteria(scores, core, std::nullopt, 1.0),
          "RMSD criteria should accept below threshold");
    check(!cc::satisfies_criteria(scores, core, std::nullopt, 0.1),
          "RMSD criteria should reject above threshold");
    check(cc::failed_criteria(scores, core, std::nullopt, 0.5).empty(),
          "RMSD equal to the maximum should pass");
    scores.rmsd = 0.500001;
    check(cc::failed_criteria(scores, core, std::nullopt, 0.5) == std::vector<std::string>{"rmsd"},
          "RMSD above the maximum should fail");
    scores.rmsd = std::numeric_limits<double>::quiet_NaN();
    check(cc::failed_criteria(scores, core, std::nullopt, std::nullopt).empty(),
          "disabled RMSD criterion should not calculate or reject RMSD");
}

void test_target_independent_perturbation_backbone_terms(const fs::path& asset_dir)
{
    cc::Config standalone = cc::parse_config_json(R"json({
      "mode":"native_perturbation",
      "sequence":["ALA","ALA","ALA","ALA","CYS"],
      "cyclization":{"type":"thioether","thioether_res":5},
      "criteria":{"hbond_count":0},
      "perturbation":{"native_pdb":"native.pdb"}
    })json");
    cc::Config target_bound = standalone;
    target_bound.target_binding_configured = true;
    target_bound.target_binding.target_residues = {{"A", 1, ""}};
    const cc::Model standalone_model = cc::build_model(standalone, asset_dir);
    const cc::Model target_model = cc::build_model(target_bound, asset_dir);
    const cc::Runtime standalone_core = cc::build_runtime(standalone_model, standalone, asset_dir);
    const cc::Runtime target_core = cc::build_runtime(target_model, target_bound, asset_dir);
    check(standalone_core.compute_cyc == target_core.compute_cyc &&
              standalone_core.compute_rep == target_core.compute_rep &&
              standalone_core.compute_hbond == target_core.compute_hbond &&
              standalone_core.compute_rama == target_core.compute_rama &&
              standalone_core.compute_omega == target_core.compute_omega &&
              standalone_core.compute_thioether == target_core.compute_thioether &&
              standalone_core.compute_disulfide == target_core.compute_disulfide,
          "standalone and target-bound perturbation must activate identical backbone objectives");

    cc::Rng rng(20260826);
    const cc::State state = cc::initialize_state(standalone_core, rng);
    const auto [coordinates, geometry] = cc::build_general_coordinates(state, standalone_core);
    const cc::Scores standalone_scores = cc::score_backbone(
        coordinates, state, geometry, standalone_core, standalone.ramp0);
    const cc::Scores target_scores = cc::score_backbone(
        coordinates, state, geometry, target_core, target_bound.ramp0);
    check_close(standalone_scores.total, target_scores.total, 1e-12,
                "optional target behavior must not change the base perturbation score");
}

void test_amide_source_full_chain_thioether_torsions(const fs::path& asset_dir)
{
    // Use GLY at source position 12 to prove that the conversion maps its
    // backbone C to CYS CB and never depends on a source side-chain CB.
    cc::Config source_config;
    source_config.mode = cc::RunMode::DeNovo;
    source_config.mode_explicit = true;
    source_config.sequence = {
        "TRP", "VAL", "GLU", "VAL", "HIS", "GLY", "GLU",
        "LYS", "PHE", "LYS", "VAL", "GLY", "ALA"};
    source_config.cyclization_type = "amide";
    source_config.weights.hbond = 0.0;
    source_config.criteria.hbond_count = 0;
    cc::validate_config(source_config);
    const cc::Model source_model = cc::build_model(source_config, asset_dir);
    const cc::Runtime source_core = cc::build_runtime(source_model, source_config, asset_dir);
    cc::Rng source_rng(20260821);
    cc::State source_state = cc::initialize_state(source_core, source_rng);
    source_state.omega[3] = deg2rad_test(160.0);
    const auto [source_coordinates, source_geometry] =
        cc::build_general_coordinates(source_state, source_core);
    (void)source_geometry;

    const fs::path source_pdb =
        fs::temp_directory_path() / "cyclicchamp_full_chain_amide_to_thioether_source.pdb";
    cc::write_pdb(source_coordinates, source_model, source_pdb);

    cc::Config config;
    config.mode = cc::RunMode::AmideToThioetherPerturbation;
    config.mode_explicit = true;
    config.perturbation_configured = true;
    config.sequence = {
        "TRP", "ALA", "ALA", "ALA", "ALA", "ALA",
        "ALA", "ALA", "ALA", "ALA", "ALA", "CYS"};
    config.cyclization_type = "thioether";
    config.thioether_res = 12;
    config.weights.hbond = 0.0;
    config.criteria.hbond_count = 0;
    config.perturbation.native_pdb = source_pdb.string();
    config.perturbation.initial_torsion_perturb = 10.0;
    config.perturbation.rmsd = cc::RmsdConfig{300.0, 2.0};
    cc::validate_config(config);
    const cc::Model model = cc::build_model(config, asset_dir);
    const cc::Runtime core = cc::build_runtime(model, config, asset_dir);
    const cc::NativeReference native = cc::build_native_reference(config, model, core);
    fs::remove(source_pdb);

    check(model.output_sequence.front() == "TRP" && model.output_sequence.back() == "CYS" &&
              std::all_of(model.output_sequence.begin() + 1, model.output_sequence.end() - 1,
                          [](const std::string& name) { return name == "ALA"; }),
          "full-chain redesign output sequence should be TRP-(ALA)10-CYS");
    check(native.atom_indices.size() == 44 && native.coordinates.size() == 44,
          "full-chain amide conversion RMSD reference must contain residues 1-11 N/CA/C/O");
    for (int r = 0; r < 11; ++r) {
        const std::array<std::pair<int, int>, 4> backbone{{
            {core.N[r], source_core.N[r]}, {core.CA[r], source_core.CA[r]},
            {core.C[r], source_core.C[r]}, {core.O[r], source_core.O[r]},
        }};
        for (const auto [destination, source] : backbone) {
            check_close(distance(native.model_coordinates[static_cast<std::size_t>(destination)],
                                 source_coordinates[static_cast<std::size_t>(source)]),
                        0.0, 1e-3, "residue 1-11 mapped native backbone coordinate");
        }
    }
    const int cys = core.n_res - 1;
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.N[cys])],
                         source_coordinates[static_cast<std::size_t>(source_core.N[11])]),
                0.0, 1e-3, "source N12 should map to CYS12 N");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.CA[cys])],
                         source_coordinates[static_cast<std::size_t>(source_core.CA[11])]),
                0.0, 1e-3, "source CA12 should map to CYS12 CA");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.CB[cys])],
                         source_coordinates[static_cast<std::size_t>(source_core.C[11])]),
                0.0, 1e-3, "source C12 should map to CYS12 CB");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.SG[cys])],
                         source_coordinates[static_cast<std::size_t>(source_core.N[12])]),
                0.0, 1e-3, "source N13 should map to CYS12 SG");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.linker_CP2)],
                         source_coordinates[static_cast<std::size_t>(source_core.CA[12])]),
                0.0, 1e-3, "source CA13 should map to linker CP2");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.linker_CO)],
                         source_coordinates[static_cast<std::size_t>(source_core.C[12])]),
                0.0, 1e-3, "source C13 should map to linker CO");
    check_close(distance(native.model_coordinates[static_cast<std::size_t>(core.linker_OP1)],
                         source_coordinates[static_cast<std::size_t>(source_core.O[12])]),
                0.0, 1e-3, "source O13 should map to linker OP1");

    const cc::State mapped_state = cc::native_state_from_reference(native, core);
    const double mapped_source_closing_omega = cc::wrap_angle(-cc::torsion(
        source_coordinates[static_cast<std::size_t>(source_core.CA[12])],
        source_coordinates[static_cast<std::size_t>(source_core.C[12])],
        source_coordinates[static_cast<std::size_t>(source_core.N[0])],
        source_coordinates[static_cast<std::size_t>(source_core.CA[0])]));
    check_angle_close(mapped_state.omega[0], mapped_source_closing_omega, 2e-3,
                      "mapped native closing omega extraction must preserve the measured source value");
    check(std::abs(mapped_source_closing_omega) > deg2rad_test(5.0) &&
              std::abs(cc::wrap_angle(mapped_source_closing_omega - cc::kPi)) > deg2rad_test(5.0),
          "mapped native closing omega test value must lie outside cis/trans windows");
    for (int r = 1; r < core.n_res; ++r) {
        check_angle_close(mapped_state.omega[static_cast<std::size_t>(r)],
                          source_state.omega[static_cast<std::size_t>(r)], 2e-3,
                          "mapped native peptide omega extraction must preserve the source value");
    }
    const std::array<double, 4> expected_chi{{
        cc::torsion(source_coordinates[static_cast<std::size_t>(source_core.N[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.CA[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.C[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.N[0])], true),
        cc::torsion(source_coordinates[static_cast<std::size_t>(source_core.N[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.CA[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.C[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.N[12])], true),
        cc::torsion(source_coordinates[static_cast<std::size_t>(source_core.CA[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.C[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.N[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.CA[12])], true),
        cc::torsion(source_coordinates[static_cast<std::size_t>(source_core.C[11])],
                    source_coordinates[static_cast<std::size_t>(source_core.N[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.CA[12])],
                    source_coordinates[static_cast<std::size_t>(source_core.C[12])], true),
    }};
    for (std::size_t i = 0; i < expected_chi.size(); ++i) {
        check_angle_close(mapped_state.thioether_chi[i], expected_chi[i], 3e-3,
                          "mapped amide-to-thioether chi extraction");
    }

    const auto [rebuilt, rebuilt_geometry] = cc::build_general_coordinates(mapped_state, core);
    check(std::isfinite(rebuilt_geometry.cyc), "mapped full-chain thioether closure should be finite");
    const double source_branch = cc::torsion(
        source_coordinates[static_cast<std::size_t>(source_core.C[10])],
        source_coordinates[static_cast<std::size_t>(source_core.N[11])],
        source_coordinates[static_cast<std::size_t>(source_core.CA[11])],
        source_coordinates[static_cast<std::size_t>(source_core.C[11])], true);
    const double rebuilt_branch = cc::torsion(
        rebuilt[static_cast<std::size_t>(core.C[10])],
        rebuilt[static_cast<std::size_t>(core.N[cys])],
        rebuilt[static_cast<std::size_t>(core.CA[cys])],
        rebuilt[static_cast<std::size_t>(core.CB[cys])], true);
    check_angle_close(rebuilt_branch, source_branch, 3e-3,
                      "existing builder should preserve the mapped C11-N-CA-CB torsion");

    const double rmsd = cc::candidate_native_rmsd(rebuilt, native);
    check(std::isfinite(rmsd), "mapped full-chain reference RMSD should be finite");
    std::vector<cc::Vec3> converted_region_changed = rebuilt;
    for (const int atom : {core.N[cys], core.CA[cys], core.C[cys], core.O[cys],
                           core.CB[cys], core.SG[cys], core.linker_CP2,
                           core.linker_CO, core.linker_OP1}) {
        converted_region_changed[static_cast<std::size_t>(atom)].x += 100.0;
    }
    check_close(cc::candidate_native_rmsd(converted_region_changed, native), rmsd, 1e-12,
                "converted residues 12-13 must be excluded from RMSD");

    cc::Rng perturb_rng(20260822);
    const cc::State perturbed = cc::initialize_perturbed_state(
        mapped_state, core, 10.0, perturb_rng, true);
    for (int r = 0; r < core.n_res; ++r) {
        const double dphi = std::abs(cc::wrap_angle(
            perturbed.phi[static_cast<std::size_t>(r)] -
            mapped_state.phi[static_cast<std::size_t>(r)]));
        const double dpsi = std::abs(cc::wrap_angle(
            perturbed.psi[static_cast<std::size_t>(r)] -
            mapped_state.psi[static_cast<std::size_t>(r)]));
        check(dphi <= deg2rad_test(10.0) + 1e-14 &&
                  dpsi <= deg2rad_test(10.0) + 1e-14,
              "initial full-chain phi/psi perturbations must remain within ten degrees");
        check(dphi > 1e-12 || dpsi > 1e-12,
              "every residue must be movable in fixedless full-chain initialization");
    }
    bool chi_changed = false;
    for (std::size_t i = 0; i < mapped_state.thioether_chi.size(); ++i) {
        const double delta = std::abs(cc::wrap_angle(
            perturbed.thioether_chi[i] - mapped_state.thioether_chi[i]));
        check(delta <= deg2rad_test(10.0) + 1e-14,
              "initial thioether perturbation must remain within ten degrees");
        chi_changed = chi_changed || delta > 1e-12;
    }
    check(chi_changed, "initial full-chain perturbation should move thioether torsions");

    config.target_binding_configured = true;
    config.target_binding.target_residues = {{"A", 1, ""}};
    config.target_binding.required_contact_fraction = 0.7;
    config.target_binding.contact_strength_threshold = 0.7;
    const fs::path manifest =
        fs::temp_directory_path() / "cyclicchamp_full_chain_thioether_manifest.json";
    cc::write_manifest(config, model, core, 1, 20260821, manifest);
    std::ifstream manifest_in(manifest);
    const std::string manifest_text((std::istreambuf_iterator<char>(manifest_in)),
                                    std::istreambuf_iterator<char>());
    fs::remove(manifest);
    check(manifest_text.find("\"placement\"") == std::string::npos &&
              manifest_text.find("\"target_pdb\"") == std::string::npos &&
              manifest_text.find("translation_k0") == std::string::npos &&
              manifest_text.find("rotation_k0") == std::string::npos,
          "combined perturbation manifest should omit unused rigid-body placement settings");
}
