// Common criteria, trajectory output, CSV, and failed-sampling behavior tests.
void test_target_score_aggregation_and_criteria()
{
    cc::Scores scores;
    scores.total = 5.0;
    scores.rep = 2.0;
    scores.cyc = 0.5;
    scores.rama = 3.0;
    scores.hbond_count = 2.0;
    scores.oversat = 0.0;
    scores.disulfide = -7.0;
    scores = cc::add_target_scores(scores, 3.0, -1.0, 0.55, 10.0);
    check_close(scores.total, -3.35, 1e-14, "target terms should use rep and reward weights");
    check_close(scores.target_rep, 3.0, 0.0, "raw target repulsion should be retained");
    check_close(scores.target_reward, -1.0, 0.0, "raw target reward should be retained");

    cc::Runtime core;
    core.criteria.cyc = 1.0;
    core.criteria.rep = 6.0;
    core.criteria.rama = 4.0;
    core.criteria.hbond_count = 2;
    core.criteria.oversat = 0.0;
    core.criteria.disulfide = -6.0;
    const cc::TargetCriterionState passing_target{4, 5, 0.6, true};
    const cc::TargetCriterionState failing_target{3, 5, 0.6, true};
    check(cc::satisfies_criteria(scores, core, passing_target),
          "target criteria should use combined repulsion and target reward");
    check(!cc::satisfies_criteria(scores, core, failing_target),
          "target contact coverage must be strictly greater than the configured fraction");
    scores.target_rep = 5.0;
    check(!cc::satisfies_criteria(scores, core, passing_target),
          "combined internal and target repulsion should enforce the rep criterion");
    const std::vector<std::string> failed = cc::failed_criteria(scores, core, passing_target);
    check(std::find(failed.begin(), failed.end(), "rep_plus_target_rep") != failed.end(),
          "target criterion diagnostics should name combined repulsion");
}
void test_accepted_trajectory_output(const fs::path& asset_dir)
{
    cc::Config config = cc::parse_config_json(R"json({
      "sequence":["GLY","ALA","ALA","GLY"],
      "cyclization":{"type":"none"},
      "write_pdb":false
    })json");
    cc::Model model = cc::build_model(config, asset_dir);
    cc::Runtime core = cc::build_runtime(model, config, asset_dir);
    cc::Rng rng(1234);
    const cc::State state = cc::initialize_state(core, rng);
    const auto [coordinates, geometry] = cc::build_general_coordinates(state, core);
    const cc::Scores scores = cc::score_backbone(coordinates, state, geometry, core, config.ramp0);
    const fs::path path = fs::temp_directory_path() / "cyclicchamp_accepted_trajectory.pdb";
    fs::remove(path);
    {
        cc::AcceptedTrajectoryWriter writer(path, model);
        writer.write_frame(coordinates, scores, "INITIALIZATION", 0);
        writer.write_frame(coordinates, scores, "SA_ACCEPTED", 7);
        check(writer.frame_count() == 2, "trajectory writer should count all frames");
        writer.finish();
    }
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    check(text.str().find("MODEL        1") != std::string::npos,
          "trajectory should contain its initialization model");
    check(text.str().find("STAGE INITIALIZATION STEP 0") != std::string::npos,
          "trajectory should label initialization");
    check(text.str().find("STAGE SA_ACCEPTED STEP 7") != std::string::npos,
          "trajectory should label accepted SA states");
    check(text.str().find("GLY B   1") != std::string::npos,
          "standalone peptide trajectories should use chain B and residue numbering from 1");
    fs::remove(path);

    const fs::path standalone_path = fs::temp_directory_path() / "cyclicchamp_chain_b.pdb";
    fs::remove(standalone_path);
    cc::write_pdb(coordinates, model, standalone_path);
    std::ifstream standalone_in(standalone_path);
    std::ostringstream standalone_text;
    standalone_text << standalone_in.rdbuf();
    check(standalone_text.str().find("GLY B   1") != std::string::npos,
          "standalone best PDBs should use peptide chain B");
    fs::remove(standalone_path);

    cc::TargetGridData target;
    cc::TargetAtom protein_atom;
    protein_atom.record_name = "ATOM";
    protein_atom.atom_name = "CA";
    protein_atom.residue_name = "ALA";
    protein_atom.chain = "T";
    protein_atom.residue_number = 9;
    protein_atom.coordinate = {1.0, 2.0, 3.0};
    protein_atom.occupancy = 1.0;
    protein_atom.original_element = "C";
    target.target_atoms.push_back(protein_atom);
    target.center_translation = {10.0, 0.0, 0.0};
    std::vector<int> fragment_atoms;
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        const int residue = model.atoms[static_cast<std::size_t>(atom)].res_index;
        if (residue >= 0 && residue <= 2) fragment_atoms.push_back(atom);
    }
    const fs::path complex_path = fs::temp_directory_path() / "cyclicchamp_target_trajectory.pdb";
    fs::remove(complex_path);
    {
        cc::AcceptedTrajectoryWriter writer(complex_path, model, &target);
        writer.write_frame_subset(coordinates, fragment_atoms, scores,
                                  "HALF_CHAIN_INITIALIZATION", 0, 1);
        writer.write_frame(coordinates, scores, "FULL_CHAIN_INITIALIZATION", 0);
        writer.finish();
    }
    std::ifstream complex_in(complex_path);
    std::ostringstream complex_text;
    complex_text << complex_in.rdbuf();
    check(complex_text.str().find("STAGE HALF_CHAIN_INITIALIZATION ATTEMPT 1 STEP 0") !=
              std::string::npos,
          "target trajectory should label the half-chain placement initialization");
    check(complex_text.str().find("ALA T   9") != std::string::npos,
          "every target trajectory model should include the target protein");
    check(complex_text.str().find("  11.000   2.000   3.000") != std::string::npos,
          "target protein trajectory coordinates should use the original PDB frame");
    check(complex_text.str().find("GLY B  10") != std::string::npos &&
              complex_text.str().find("ALA B  11") != std::string::npos,
          "target trajectory peptide residues should use chain B and continue after the target numbering");
    fs::remove(complex_path);

    const fs::path best_complex_path = fs::temp_directory_path() / "cyclicchamp_target_best.pdb";
    fs::remove(best_complex_path);
    cc::write_complex_pdb(coordinates, model, target, best_complex_path);
    std::ifstream best_complex_in(best_complex_path);
    std::ostringstream best_complex_text;
    best_complex_text << best_complex_in.rdbuf();
    check(best_complex_text.str().find("GLY B  10") != std::string::npos &&
              best_complex_text.str().find("GLY B  13") != std::string::npos,
          "target best PDB peptide numbering should continue after the target residues");
    fs::remove(best_complex_path);
}

void test_results_csv_schema()
{
    const std::string expected_header =
        "trajectory_id,best_stage,initialization_accepted_steps,initialization_best_step,"
        "sa_accepted_steps,sa_best_step,failed_criteria,total,cyc,internal_rep,hbond_count,"
        "hbond,oversat,rama,omega,thioether,target_rep,target_reward,"
        "rmsd,placement_contact_fraction,target_contact_fraction,sa_seconds,pdb_seconds,mode\n";
    check(cc::result_csv_header() == expected_header, "results CSV header should use the compact schema");

    cc::TrajectoryResult result;
    result.trajectory_id = 7;
    result.best_stage = "full_chain";
    result.placement_accept_count = 11;
    result.placement_best_step = 23;
    result.accept_count = 31;
    result.best_step = 42;
    result.failed_criteria = "cyc;hbond_count";
    result.scores.total = 1;
    result.scores.cyc = 2;
    result.scores.rep = 3;
    result.scores.hbond_count = 4;
    result.scores.hbond = 5;
    result.scores.oversat = 6;
    result.scores.rama = 7;
    result.scores.omega = 8;
    result.scores.thioether = 9;
    result.scores.target_rep = 10;
    result.scores.target_reward = 11;
    result.scores.rmsd = 1.5;
    result.placement_contact_fraction = 0.5;
    result.target_contact_fraction = 0.75;
    result.sa_seconds = 12;
    result.pdb_seconds = 13;
    result.mode = cc::RunMode::NativePerturbation;
    const std::string expected_row =
        "7,full_chain,11,23,31,42,cyc;hbond_count,1,2,3,4,5,6,7,8,9,10,11,1.5,0.5,0.75,12,13,native_perturbation\n";
    check(cc::result_to_csv_row(result) == expected_row,
          "results CSV row should match the compact column order");

    result.placement_accept_count = -1;
    result.placement_best_step = -1;
    result.best_step = -1;
    const std::string blank_steps = cc::result_to_csv_row(result);
    check(blank_steps.find("7,full_chain,,,31,,") == 0,
          "inapplicable initialization and SA best steps should be blank");
}

void test_failed_trajectory_skips_best_output(const fs::path& asset_dir)
{
    const fs::path outdir = fs::temp_directory_path() / "cyclicchamp_failed_output_test";
    fs::remove_all(outdir);
    fs::create_directories(outdir);
    cc::Config config = cc::parse_config_json(R"json({
      "sequence":["GLY","ALA","ALA","GLY"],
      "cyclization":{"type":"none"},
      "num_trajectories":1,
      "steps":2,
      "seed":1234,
      "write_pdb":true,
      "write_trajectory":true,
      "verbose":false,
      "criteria":{"hbond_count":999}
    })json");
    config.outdir = outdir.string();
    cc::Model model = cc::build_model(config, asset_dir);
    cc::Runtime core = cc::build_runtime(model, config, asset_dir);
    const cc::TrajectoryResult result = cc::run_trajectory(
        1, config, model, core, nullptr);
    check(!result.has_candidate, "impossible criteria should mark the trajectory as failed");
    check(std::isfinite(result.scores.total), "failed trajectory should retain best-state energies");
    check(result.failed_criteria.find("hbond_count") != std::string::npos,
          "failed trajectory should report its failed criterion");
    check(!fs::exists(outdir / "SA000001_best.pdb"),
          "failed trajectory should not write a best PDB");
    const fs::path trajectory_path = outdir / "SA000001_trajectory.pdb";
    check(fs::exists(trajectory_path),
          "failed trajectory should write its accepted-state trajectory");
    std::ifstream trajectory_in(trajectory_path);
    std::ostringstream trajectory_text;
    trajectory_text << trajectory_in.rdbuf();
    const std::string trajectory_contents = trajectory_text.str();
    int model_count = 0;
    std::size_t model_position = 0;
    while ((model_position = trajectory_contents.find("MODEL", model_position)) != std::string::npos) {
        ++model_count;
        model_position += 5;
    }
    check(model_count == result.accept_count + 1,
          "trajectory should contain initialization plus every accepted state");
    check(result.best_step >= 0 && result.best_step <= result.accept_count,
          "SA best step should index the initial or an accepted SA state");
    const std::string row = cc::result_to_csv_row(result);
    check(row.find("hbond_count") != std::string::npos,
          "results row should include failed criteria");
    fs::remove_all(outdir);
}

void test_failed_half_chain_initialization_skips_best_output(const fs::path& asset_dir)
{
    const fs::path outdir = fs::temp_directory_path() / "cyclicchamp_failed_target_initialization";
    fs::remove_all(outdir);
    fs::create_directories(outdir);
    cc::Config config = cc::parse_config_json(R"json({
      "mode":"de_novo",
      "sequence":["ALA","ALA","ALA","ALA","ALA","ALA","ALA"],
      "cyclization":{"type":"none"},
      "num_trajectories":1,
      "steps":3,
      "seed":1234,
      "write_pdb":true,
      "write_trajectory":true,
      "verbose":false,
      "target_binding":{
        "target_pdb":"unused.pdb",
        "target_residues":[{"chain":"A","residue":1},{"chain":"A","residue":2}],
        "placement":{"steps":4,"max_attempts":1,
          "criteria":{"required_contact_fraction":0.5,"contact_strength_threshold":0.1}}
      }
    })json");
    config.outdir = outdir.string();
    cc::Model model = cc::build_model(config, asset_dir);
    cc::Runtime core = cc::build_runtime(model, config, asset_dir);

    cc::TargetGridData grid = synthetic_grid(
        12, -6.0, 1.0, cc::peptide_target_probes(model));
    grid.target_ca = {{0.0, 0.0, 0.0}, {1000.0, 0.0, 0.0}};
    grid.target_residues = config.target_binding.target_residues;
    cc::TargetAtom protein_atom;
    protein_atom.record_name = "ATOM";
    protein_atom.atom_name = "CA";
    protein_atom.residue_name = "ALA";
    protein_atom.chain = "A";
    protein_atom.residue_number = 1;
    protein_atom.coordinate = {0.0, 0.0, 0.0};
    protein_atom.occupancy = 1.0;
    protein_atom.original_element = "C";
    grid.target_atoms.push_back(protein_atom);
    const cc::TargetSamplingContext target = cc::build_target_sampling_context(
        cc::view_target_grid(grid), config, model);

    const cc::TrajectoryResult result = cc::run_trajectory(
        1, config, model, core, &target);
    check(!result.has_candidate, "failed placement gate must not produce a candidate");
    check(result.best_stage == "initialization", "failed placement should report initialization stage");
    check(result.failed_criteria == "placement_target_contact_fraction",
          "failed placement should name its progression gate");
    check(result.accept_count == 0, "failed placement should have no full-chain accepted moves");
    check(result.placement_attempts == 1,
          "failed placement should retain attempt metadata");
    check(result.placement_contact_fraction <= 0.5,
          "failed placement should retain its contact coverage");
    check(result.placement_best_step >= 0 &&
              result.placement_best_step <= result.placement_accept_count,
          "initialization best step should index the initial or an accepted placement state");
    check(std::isfinite(result.scores.total) && std::isfinite(result.scores.rep) &&
              std::isfinite(result.scores.target_rep) && std::isfinite(result.scores.target_reward),
          "failed placement should report initialization score terms");
    check(std::isnan(result.scores.cyc) && std::isnan(result.scores.rama),
          "failed placement should mark unavailable full-chain terms as NaN");
    check(!fs::exists(outdir / "SA000001_best.pdb"),
          "failed placement should not write a best half-chain PDB");
    const fs::path trajectory_path = outdir / "SA000001_trajectory.pdb";
    check(fs::exists(trajectory_path),
          "failed placement should retain its initialization trajectory");

    std::ifstream trajectory_in(trajectory_path);
    std::ostringstream trajectory_text;
    trajectory_text << trajectory_in.rdbuf();
    const std::string trajectory_contents = trajectory_text.str();
    int model_count = 0;
    std::size_t model_position = 0;
    while ((model_position = trajectory_contents.find("MODEL", model_position)) != std::string::npos) {
        ++model_count;
        model_position += 5;
    }
    check(model_count == result.placement_accept_count + 1,
          "failed placement trajectory should contain initialization and accepted moves only");
    check(trajectory_contents.find("HALF_CHAIN_INITIALIZATION") != std::string::npos,
          "failed placement trajectory should contain its half-chain initialization");
    check(trajectory_contents.find("FULL_CHAIN_INITIALIZATION") == std::string::npos,
          "failed placement trajectory must not contain a full-chain stage");
    fs::remove_all(outdir);
}
