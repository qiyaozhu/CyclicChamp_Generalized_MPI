// Target PDB, placement helpers, grid scoring, cache, and transport codec tests.
std::string target_pdb_atom(const char* record,
                            int serial,
                            const char* atom,
                            char altloc,
                            const char* residue,
                            const char* chain,
                            int residue_number,
                            const char* insertion_code,
                            double x,
                            double y,
                            double z,
                            double occupancy,
                            const char* element)
{
    char line[160];
    std::snprintf(line, sizeof(line), "%-6s%5d %-4s%c%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s",
                  record, serial, atom, altloc, residue, chain, residue_number, insertion_code,
                  x, y, z, occupancy, 0.0, element);
    return line;
}

fs::path write_target_test_pdb(const std::string& suffix)
{
    const fs::path path = fs::temp_directory_path() / ("cyclicchamp_target_" + suffix + ".pdb");
    std::ofstream out(path);
    out << "MODEL        1\n";
    out << "MODRES 1ABC MSE A  18  MET  SELENOMETHIONINE\n";
    out << target_pdb_atom("ATOM", 1, "CA", 'A', "ALA", "A", 17, "", 0, 0, 0, 0.8, "C") << '\n';
    out << target_pdb_atom("ATOM", 2, "CB", 'A', "ALA", "A", 17, "", 0, 1, 0, 0.8, "C") << '\n';
    out << target_pdb_atom("ATOM", 3, "CA", 'B', "ALA", "A", 17, "", 2, 0, 0, 0.9, "C") << '\n';
    out << target_pdb_atom("ATOM", 4, "N", ' ', "ALA", "A", 17, "", -1, 0, 0, 1.0, "N") << '\n';
    out << target_pdb_atom("ATOM", 5, "CA", ' ', "MSE", "A", 42, "A", 10, 0, 0, 1.0, "C") << '\n';
    out << target_pdb_atom("HETATM", 6, "O", ' ', "HOH", "A", 90, "", 4, 4, 4, 1.0, "O") << '\n';
    out << target_pdb_atom("HETATM", 7, "ZN", ' ', "ZN", "A", 91, "", 5, 5, 5, 1.0, "ZN") << '\n';
    out << target_pdb_atom("HETATM", 8, "C1", ' ', "LIG", "A", 92, "", 6, 6, 6, 1.0, "C") << '\n';
    out << target_pdb_atom("ATOM", 10, "CA", ' ', "ALA", "B", 1, "", 20, 0, 0, 1.0, "C") << '\n';
    out << "ENDMDL\n";
    out << "MODEL        2\n";
    out << target_pdb_atom("ATOM", 9, "CA", ' ', "ALA", "A", 17, "", 99, 99, 99, 1.0, "C") << '\n';
    out << "ENDMDL\n";
    return path;
}

bool warning_contains(const std::vector<std::string>& warnings, const std::string& text)
{
    return std::any_of(warnings.begin(), warnings.end(), [&](const std::string& warning) {
        return warning.find(text) != std::string::npos;
    });
}

void test_target_pdb_processing(const fs::path& asset_dir)
{
    const fs::path pdb = write_target_test_pdb("processing");
    cc::TargetBindingConfig config;
    config.target_pdb = pdb.string();
    config.target_residues = {{"A", 17, ""}, {"A", 42, "A"}};
    cc::TargetPdbData target = cc::read_target_pdb(pdb, config, asset_dir);
    cc::TargetPdbData chain_a_target =
        cc::read_target_pdb(pdb, config, asset_dir, "A");
    try {
        cc::TargetBindingConfig missing = config;
        missing.target_residues = {{"A", 99, ""}};
        (void)cc::read_target_pdb(pdb, missing, asset_dir);
        check(false, "missing selected target CA should be rejected");
    } catch (const std::exception&) {
    }
    fs::remove(pdb);

    check(target.atoms.size() == 8, "unfiltered target PDB should retain both protein chains");
    check(chain_a_target.atoms.size() == 7 &&
              std::all_of(chain_a_target.atoms.begin(), chain_a_target.atoms.end(),
                          [](const cc::TargetAtom& atom) { return atom.chain == "A"; }),
          "perturbation target parsing must retain only target chain A");
    check(chain_a_target.source_hash != target.source_hash,
          "chain-filtered and unfiltered target grids must use distinct cache keys");
    const auto selected_altloc = std::find_if(target.atoms.begin(), target.atoms.end(), [](const cc::TargetAtom& atom) {
        return atom.serial == 1;
    });
    check(selected_altloc != target.atoms.end() && selected_altloc->record_name == "ATOM" &&
              selected_altloc->altloc == "A" && std::abs(selected_altloc->occupancy - 0.8) < 1e-14,
          "target PDB should preserve selected atom record, altloc, and occupancy");
    const auto retained_hetatm = std::find_if(target.atoms.begin(), target.atoms.end(), [](const cc::TargetAtom& atom) {
        return atom.serial == 6;
    });
    check(retained_hetatm != target.atoms.end() && retained_hetatm->record_name == "HETATM",
          "target PDB should preserve HETATM record types");
    check(target.target_ca.size() == 2, "target PDB selected CA count");
    check_close(target.center_translation.x, 5.0, 1e-12, "target CA centroid x");
    check_close(target.target_ca[0].x, -5.0, 1e-12, "selected altloc should use total residue occupancy");
    check_close(target.target_ca[1].x, 5.0, 1e-12, "insertion-code target CA selection");
    check_close(target.target_ca[0].x + target.target_ca[1].x, 0.0, 1e-12, "centered target CAs sum to zero");

    const auto zinc = std::find_if(target.atoms.begin(), target.atoms.end(), [](const cc::TargetAtom& atom) {
        return atom.serial == 7;
    });
    check(zinc != target.atoms.end(), "unsupported-element atom should be retained");
    check(zinc->lj_kind == "Hapo", "unsupported element should map to Hapo");
    check_close(zinc->scale, 0.5, 1e-14, "unsupported element should use sidechain scale");
    const auto carbonyl = std::find_if(target.atoms.begin(), target.atoms.end(), [](const cc::TargetAtom& atom) {
        return atom.atom_name == "CA" && atom.residue_number == 42;
    });
    check(carbonyl != target.atoms.end() && carbonyl->lj_kind == "CAbb", "target CA should map to CAbb");
    check_close(carbonyl->scale, 1.0, 1e-14, "target CA should use backbone scale");

    check(warning_contains(target.warnings, "additional PDB models ignored"), "additional model warning");
    check(warning_contains(target.warnings, "MODRES"), "MODRES warning");
    check(warning_contains(target.warnings, "solvent atoms"), "solvent warning");
    check(warning_contains(target.warnings, "ion atoms"), "ion warning");
    check(warning_contains(target.warnings, "likely ligand"), "ligand warning");
    check(warning_contains(target.warnings, "noncanonical"), "noncanonical warning");
    check(warning_contains(target.warnings, "serial=7 atom=ZN"), "unsupported element warning should identify the atom");

    cc::TargetGridData frame;
    frame.center_translation = target.center_translation;
    const cc::Vec3 original{8, 2, -1};
    const cc::Vec3 centered = cc::original_to_target_frame(frame, original);
    const cc::Vec3 restored = cc::target_to_original_frame(frame, centered);
    check_close(distance(original, restored), 0.0, 1e-14, "target frame inverse transform");
}

cc::TargetGridData synthetic_grid(std::uint32_t n, double edge_min, double spacing,
                                  std::vector<cc::TargetProbe> probes)
{
    cc::TargetGridData grid;
    grid.edge_min = {edge_min, edge_min, edge_min};
    grid.edge_max = {edge_min + spacing * n, edge_min + spacing * n, edge_min + spacing * n};
    grid.spacing = spacing;
    grid.boundary_margin = 2.0;
    grid.boundary_edge_penalty = 0.0;
    grid.nx = n;
    grid.ny = n;
    grid.nz = n;
    grid.probes = std::move(probes);
    grid.values.assign(grid.value_count(), 0.0F);
    return grid;
}

void test_target_fragment_placement_helpers(const fs::path& asset_dir)
{
    check(cc::half_chain_fragment_residues(11) == std::vector<int>({3, 4, 5, 6, 7}),
          "11-residue target fragment should contain residues 4 through 8");
    check(cc::half_chain_fragment_residues(12) == std::vector<int>({3, 4, 5, 6, 7, 8}),
          "12-residue target fragment should contain residues 4 through 9");
    check(cc::half_chain_fragment_residues(10) == std::vector<int>({3, 4, 5, 6, 7}),
          "even target fragment should retain the upper-middle root");
    check(!cc::placement_contact_qualified(1, 2, 0.5),
          "placement contact fraction equality must fail");
    check(cc::placement_contact_qualified(2, 3, 0.5),
          "placement contact fraction strictly above the threshold must pass");

    cc::Config config = cc::parse_config_json(R"json({
      "mode":"de_novo",
      "sequence":["ALA","ALA","ALA","ALA","ALA","ALA","ALA"],
      "steps":5,
      "criteria":{"rep_factor":100000},
      "target_binding":{
        "target_pdb":"unused.pdb",
        "target_residues":[{"chain":"A","residue":1}],
        "placement":{"steps":5,"max_attempts":1,
          "criteria":{"required_contact_fraction":0,"contact_strength_threshold":0}}
      }
    })json");
    cc::Config three_residue = config;
    three_residue.sequence = {"ALA", "ALA", "ALA"};
    check(cc::build_model(three_residue, asset_dir).n_res == 3,
          "target placement should accept the minimum three-residue peptide");
    cc::Model model = cc::build_model(config, asset_dir);
    cc::Runtime core = cc::build_runtime(model, config, asset_dir);
    const double expected_target_t0 =
        core.weights.cyc * config.schedule.t0_coeff_cyc +
        core.weights.rep * config.schedule.t0_coeff_rep * model.n_res +
        core.weights.hbond * config.schedule.t0_coeff_hbond +
        core.weights.rama * config.schedule.t0_coeff_rama * model.n_res +
        config.weights.target_reward * config.schedule.t0_coeff_target_reward;
    check_close(core.schedule.t0, expected_target_t0, 1e-12,
                "target runtime t0 should include the target reward contribution");
    cc::Rng rng(444);
    const cc::State state = cc::initialize_state(core, rng);
    const std::vector<int> residues = cc::half_chain_fragment_residues(model.n_res);
    const std::vector<cc::Vec3> fragment = cc::build_middle_fragment_coordinates(
        state, core, residues.front(), residues.back());
    const std::vector<cc::Vec3> full_coordinates = cc::build_general_coordinates(state, core).first;
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        const int residue = model.atoms[static_cast<std::size_t>(atom)].res_index;
        if (residue >= residues.front() && residue <= residues.back()) {
            check_close(distance(fragment[static_cast<std::size_t>(atom)],
                                 full_coordinates[static_cast<std::size_t>(atom)]),
                        0.0, 1e-12,
                        "half-chain coordinates should match the same region of the full builder");
        }
    }

    cc::State changed_outer = state;
    for (int residue = 0; residue < model.n_res; ++residue) {
        if (residue >= residues.front() && residue <= residues.back()) continue;
        changed_outer.phi[static_cast<std::size_t>(residue)] += 0.4;
        changed_outer.psi[static_cast<std::size_t>(residue)] -= 0.3;
        changed_outer.omega[static_cast<std::size_t>(residue)] += 0.2;
    }
    const std::vector<cc::Vec3> fragment_changed =
        cc::build_middle_fragment_coordinates(
            changed_outer, core, residues.front(), residues.back());
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        const int residue = model.atoms[static_cast<std::size_t>(atom)].res_index;
        if (residue >= residues.front() && residue <= residues.back()) {
            check_close(distance(fragment[static_cast<std::size_t>(atom)],
                                 fragment_changed[static_cast<std::size_t>(atom)]),
                        0.0, 1e-12, "fragment coordinates should not depend on outer torsions");
        }
    }

    const cc::State fragment_move = cc::propose_residue_torsion_move(
        state, core, residues, deg2rad_test(10.0), deg2rad_test(3.0), deg2rad_test(5.0), rng);
    for (int residue = 0; residue < model.n_res; ++residue) {
        if (residue >= residues.front() && residue <= residues.back()) continue;
        check_close(fragment_move.phi[static_cast<std::size_t>(residue)],
                    state.phi[static_cast<std::size_t>(residue)], 0.0,
                    "fragment proposal should not move outer phi");
        check_close(fragment_move.psi[static_cast<std::size_t>(residue)],
                    state.psi[static_cast<std::size_t>(residue)], 0.0,
                    "fragment proposal should not move outer psi");
        check_close(fragment_move.omega[static_cast<std::size_t>(residue)],
                    state.omega[static_cast<std::size_t>(residue)], 0.0,
                    "fragment proposal should not move outer omega");
    }

    const int root_ca = model.idx[static_cast<std::size_t>(model.n_res / 2)].CA;
    cc::RigidPose pose;
    pose.rotation = {std::sqrt(0.5), 0.0, 0.0, std::sqrt(0.5)};
    pose.root_ca_position = {4.0, -3.0, 2.0};
    const std::vector<cc::Vec3> placed = cc::apply_target_pose(fragment, root_ca, pose);
    check_close(distance(placed[static_cast<std::size_t>(root_ca)], pose.root_ca_position),
                0.0, 1e-12, "rigid pose should fix the middle CA position");
    check_close(distance(placed[static_cast<std::size_t>(model.idx[2].N)],
                         placed[static_cast<std::size_t>(model.idx[4].C)]),
                distance(fragment[static_cast<std::size_t>(model.idx[2].N)],
                         fragment[static_cast<std::size_t>(model.idx[4].C)]),
                1e-12, "rigid pose should preserve fragment distances");

    cc::TargetGridData grid = synthetic_grid(
        12, -6.0, 1.0, cc::peptide_target_probes(model));
    grid.center_translation = {7.0, -2.0, 4.0};
    grid.target_ca = {{0.0, 0.0, 0.0}};
    grid.target_residues = config.target_binding.target_residues;
    const cc::TargetSamplingContext target = cc::build_target_sampling_context(
        cc::view_target_grid(grid), config, model);
    check(target.fragment_residues == residues, "target context fragment residue selection");
    check(target.fragment_eligible_ca_atoms.size() == residues.size(),
          "all alanine half-chain CAs should be reward eligible");

    const cc::RigidPose known_pose = pose;
    const std::vector<cc::Vec3> known_placed = cc::apply_target_pose(
        full_coordinates, root_ca, known_pose);
    cc::NativeReference native_reference;
    native_reference.enabled = true;
    native_reference.model_coordinates.resize(static_cast<std::size_t>(model.n_atoms));
    native_reference.has_model_coordinate.assign(static_cast<std::size_t>(model.n_atoms), 1);
    for (int atom = 0; atom < model.n_atoms; ++atom) {
        native_reference.model_coordinates[static_cast<std::size_t>(atom)] =
            known_placed[static_cast<std::size_t>(atom)] + grid.center_translation;
    }
    for (int residue = 0; residue < model.n_res; ++residue) {
        native_reference.atom_indices.push_back(model.idx[static_cast<std::size_t>(residue)].N);
        native_reference.atom_indices.push_back(model.idx[static_cast<std::size_t>(residue)].CA);
        native_reference.atom_indices.push_back(model.idx[static_cast<std::size_t>(residue)].C);
        native_reference.atom_indices.push_back(model.idx[static_cast<std::size_t>(residue)].O);
    }
    const cc::RigidPose recovered_pose = cc::native_target_pose(
        full_coordinates, native_reference, target, core);
    const std::vector<cc::Vec3> recovered = cc::apply_target_pose(
        full_coordinates, root_ca, recovered_pose);
    for (int atom : {model.idx[3].N, model.idx[3].CA, model.idx[3].C,
                     model.idx[5].N, model.idx[5].CA, model.idx[5].C}) {
        check_close(distance(recovered[static_cast<std::size_t>(atom)],
                             known_placed[static_cast<std::size_t>(atom)]),
                    0.0, 1e-10, "native target pose should recover the fixed binding frame");
    }

    int placement_initial_frames = 0;
    int placement_accepted_frames = 0;
    const cc::PlacementResult placement = cc::place_target_fragment(
        config, model, core, target, rng,
        [&](const std::vector<cc::Vec3>& trace_coordinates,
            const cc::Scores& trace_scores,
            const std::string& stage,
            int attempt,
            int step) {
            check(trace_coordinates.size() == static_cast<std::size_t>(model.n_atoms),
                  "placement trace should retain model-indexed coordinates");
            check(std::isfinite(trace_scores.total), "placement trace scores should be finite");
            check(attempt >= 1, "placement trace should identify its attempt");
            if (stage == "HALF_CHAIN_INITIALIZATION") {
                ++placement_initial_frames;
                check(step == 0, "placement initialization should use step zero");
            } else if (stage == "HALF_CHAIN_ACCEPTED") {
                ++placement_accepted_frames;
                check(step == placement_accepted_frames,
                      "accepted placement frames should use accepted-state ordinals");
            } else {
                check(false, "unexpected placement trace stage");
            }
        });
    check(placement.valid, "zero-grid target placement should find a valid fragment");
    check(placement.best_step > 0,
          "only accepted placement proposals should qualify for full-chain progression");
    check(placement.best_step <= placement.accept_count,
          "placement best step should index an accepted placement state");
    check(placement.attempts == 1, "valid fragment placement should not consume retries");
    check(placement.proposal_count == config.target_binding.placement.steps,
          "fragment placement should run the configured proposal count");
    check(placement_initial_frames == placement.attempts,
          "placement trace should include each half-chain initialization");
    check(placement_accepted_frames == placement.accept_count,
          "placement trace should include every accepted fragment move");
    const cc::State full = cc::initialize_full_state_from_placement(placement, core, rng);
    for (const int residue : residues) {
        const std::size_t r = static_cast<std::size_t>(residue);
        check_close(full.phi[r], placement.state.phi[r], 0.0, "full state should preserve fragment phi");
        check_close(full.psi[r], placement.state.psi[r], 0.0, "full state should preserve fragment psi");
        check_close(full.omega[r], placement.state.omega[r], 0.0, "full state should preserve fragment omega");
    }

    std::vector<bool> phi_moved(residues.size(), false);
    std::vector<bool> psi_moved(residues.size(), false);
    std::vector<bool> omega_moved(residues.size(), false);
    cc::Rng full_sa_rng(9876);
    const double phi_psi_radius = core.schedule.phi_psi_radius.front();
    const double omega_radius = core.schedule.omega_threshold.front();
    for (int trial = 0; trial < 100; ++trial) {
        const cc::State proposed = cc::propose_state_move(full, core, 0, full_sa_rng);
        for (std::size_t i = 0; i < residues.size(); ++i) {
            const std::size_t r = static_cast<std::size_t>(residues[i]);
            const double dphi = cc::wrap_angle(proposed.phi[r] - full.phi[r]);
            const double dpsi = cc::wrap_angle(proposed.psi[r] - full.psi[r]);
            const double domega = cc::wrap_angle(proposed.omega[r] - full.omega[r]);
            check(std::hypot(dphi, dpsi) <= phi_psi_radius + 1e-14,
                  "placement-residue phi/psi should use the global full-chain move radius");
            check(std::abs(domega) <= omega_radius + 1e-14,
                  "placement-residue omega should use the global full-chain move radius");
            check(cc::rama_allowed(proposed.phi[r], proposed.psi[r], core, residues[i]),
                  "placement-residue full-chain proposals must remain Rama allowed");
            check(std::abs(cc::wrap_angle(proposed.omega[r] - proposed.omega_target[r])) <=
                      proposed.omega_bound[r] + 1e-14,
                  "placement-residue full-chain omega must remain in its allowed region");
            phi_moved[i] = phi_moved[i] || std::abs(dphi) > 1e-12;
            psi_moved[i] = psi_moved[i] || std::abs(dpsi) > 1e-12;
            omega_moved[i] = omega_moved[i] || std::abs(domega) > 1e-12;
        }
    }
    for (std::size_t i = 0; i < residues.size(); ++i) {
        check(phi_moved[i] && psi_moved[i] && omega_moved[i],
              "every placement-residue phi, psi, and omega must remain movable in full-chain SA");
    }
}

void test_target_probe_and_atom_mappings(const fs::path& asset_dir)
{
    cc::Config config = cc::parse_config_json(R"json({
      "sequence":["CYS","GLY","PRO","ALA"],
      "cyclization":{"type":"thioether","thioether_res":4}
    })json");
    // Use a valid thioether endpoint while retaining all relevant atom kinds.
    config.sequence = {"CYS", "GLY", "PRO", "CYS"};
    cc::Model model = cc::build_model(config, asset_dir);
    const std::vector<cc::TargetProbe> probes = cc::peptide_target_probes(model);
    check(probes.size() > 5, "probe channels should be exact LJ pairs and may exceed five elements");
    for (std::size_t i = 1; i < probes.size(); ++i) {
        check(probes[i - 1].radius != probes[i].radius || probes[i - 1].well_depth != probes[i].well_depth,
              "probe channels should be deduplicated by LJ values");
    }
    const std::vector<std::size_t> channels = cc::peptide_probe_channels(model, probes);
    check(channels.size() == static_cast<std::size_t>(model.n_atoms), "one target probe channel per peptide atom");
    const std::vector<int> eligible = cc::reward_eligible_ca_atoms(model);
    check(std::find(eligible.begin(), eligible.end(), model.idx.back().CA) == eligible.end(),
          "thioether cysteine CA should be excluded from target reward");

    const fs::path pdb = fs::temp_directory_path() / "cyclicchamp_target_mappings.pdb";
    std::ofstream out(pdb);
    out << target_pdb_atom("ATOM", 1, "C", ' ', "ALA", "A", 1, "", 0, 0, 0, 1, "C") << '\n';
    out << target_pdb_atom("ATOM", 2, "CB", ' ', "ALA", "A", 1, "", 1, 0, 0, 1, "C") << '\n';
    out << target_pdb_atom("ATOM", 3, "OXT", ' ', "ALA", "A", 1, "", 2, 0, 0, 1, "O") << '\n';
    out << target_pdb_atom("ATOM", 4, "O", ' ', "ALA", "A", 1, "", 3, 0, 0, 1, "O") << '\n';
    out << target_pdb_atom("ATOM", 5, "N", ' ', "ALA", "A", 1, "", 4, 0, 0, 1, "N") << '\n';
    out << target_pdb_atom("ATOM", 6, "SG", ' ', "CYS", "A", 2, "", 5, 0, 0, 1, "S") << '\n';
    out << target_pdb_atom("ATOM", 7, "H", ' ', "ALA", "A", 1, "", 6, 0, 0, 1, "H") << '\n';
    out << target_pdb_atom("ATOM", 8, "CA", ' ', "ALA", "A", 1, "", 0, 1, 0, 1, "C") << '\n';
    out.close();
    cc::TargetBindingConfig binding;
    binding.target_residues = {{"A", 1, ""}};
    const cc::TargetPdbData target = cc::read_target_pdb(pdb, binding, asset_dir);
    fs::remove(pdb);
    auto kind = [&](int serial) {
        return std::find_if(target.atoms.begin(), target.atoms.end(), [=](const cc::TargetAtom& atom) {
            return atom.serial == serial;
        })->lj_kind;
    };
    check(kind(1) == "CObb", "target carbonyl C mapping");
    check(kind(2) == "CAbb", "target non-carbonyl C mapping");
    check(kind(3) == "OOC", "target OXT mapping");
    check(kind(4) == "OCbb", "target O mapping");
    check(kind(5) == "Nbb", "target N mapping");
    check(kind(6) == "SH1", "target S mapping");
    check(kind(7) == "Hapo", "target H mapping");
}

void test_target_grid_construction_and_interpolation()
{
    cc::TargetPdbData target;
    target.source_hash = 1;
    target.center_translation = {};
    target.target_ca = {{0, 0, 0}};
    cc::TargetAtom atom;
    atom.coordinate = {3.01, 3.01, 0.5};
    atom.radius = 2.0;
    atom.well_depth = 0.1;
    atom.scale = 1.0;
    target.atoms = {atom};
    cc::TargetBindingConfig config;
    config.target_residues = {{"A", 1, ""}};
    config.grid.spacing = 1.0;
    config.grid.bounds = std::array<cc::Vec3, 2>{cc::Vec3{0, 0, 0}, cc::Vec3{5, 5, 2}};
    config.grid.boundary_edge_penalty = 0.0;
    const std::vector<cc::TargetProbe> probes{{2.0, 0.1}};
    cc::TargetGridData grid = cc::build_target_grid(target, config, probes, 7);
    check(grid.values.front() > 0.0F, "conservative neighbor bins must include the (3,3,0) atom bin");

    cc::TargetPdbData second = target;
    second.atoms[0].coordinate = {0.5, 0.5, 0.5};
    second.atoms[0].scale = 0.5;
    cc::TargetPdbData combined = target;
    combined.atoms.push_back(second.atoms[0]);
    const cc::TargetGridData grid_second = cc::build_target_grid(second, config, probes, 8);
    const cc::TargetGridData grid_combined = cc::build_target_grid(combined, config, probes, 9);
    check_close(grid_combined.values.front(), static_cast<double>(grid.values.front() + grid_second.values.front()),
                2e-4, "target grid should sum atom repulsions with scaling");
    const double ratio = 5.0 / 3.0;
    const double expected_at_zero = 0.5 * 0.1 *
        (13.0 * std::pow(ratio, 12) - 14.0 * std::pow(ratio, 6) + 1.0);
    check_close(grid_second.values.front(), expected_at_zero, 2e-4,
                "target grid should use the linearly softened LJ value and atom scale");

    cc::TargetGridData linear = synthetic_grid(3, 0.0, 1.0, probes);
    for (std::uint32_t z = 0; z < 3; ++z) {
        for (std::uint32_t y = 0; y < 3; ++y) {
            for (std::uint32_t x = 0; x < 3; ++x) {
                const double px = x + 0.5;
                const double py = y + 0.5;
                const double pz = z + 0.5;
                linear.values[(static_cast<std::size_t>(z) * 3 + y) * 3 + x] =
                    static_cast<float>(px + 2.0 * py + 3.0 * pz);
            }
        }
    }
    check_close(cc::sample_target_repulsion(cc::view_target_grid(linear), {1.0, 1.0, 1.0}, 0),
                6.0, 1e-6, "trilinear interpolation of a linear field");
    check_close(cc::sample_target_repulsion(cc::view_target_grid(linear), {0.5, 0.5, 0.5}, 0),
                3.0, 1e-6, "grid cell-center interpolation");
}

void test_target_boundary_wall()
{
    cc::TargetGridData grid = synthetic_grid(10, 0.0, 1.0, {{2.0, 0.1}});
    grid.boundary_margin = 2.0;
    grid.boundary_edge_penalty = 50.0;
    const double y = 5.0;
    check_close(cc::target_boundary_wall(grid, {2.0, y, y}), 0.0, 1e-12, "wall at inner margin");
    check_close(cc::target_boundary_wall(grid, {1.0, y, y}), 12.5, 1e-12, "wall one angstrom inside edge");
    check_close(cc::target_boundary_wall(grid, {0.0, y, y}), 50.0, 1e-12, "wall at grid face");
    check_close(cc::target_boundary_wall(grid, {-1.0, y, y}), 112.5, 1e-12, "wall one angstrom outside");
    check_close(cc::target_boundary_wall(grid, {-2.0, y, y}), 200.0, 1e-12, "wall two angstrom outside");
    check_close(cc::target_boundary_wall(grid, {-1.0, -1.0, y}), 225.0, 1e-12, "corner wall accumulation");
}

void test_target_reward_and_exclusions(const fs::path& asset_dir)
{
    cc::Config config = cc::parse_config_json(R"json({
      "mode":"de_novo",
      "sequence":["ALA","ALA","ALA","ALA"],
      "cyclization":{"type":"amide"},
      "target_binding":{
        "target_pdb":"unused.pdb",
        "target_residues":[{"chain":"A","residue":1}]
      }
    })json");
    cc::Model model = cc::build_model(config, asset_dir);
    const std::vector<cc::TargetProbe> probes = cc::peptide_target_probes(model);
    cc::TargetGridData grid = synthetic_grid(60, -30.0, 1.0, probes);
    grid.target_ca = {{0, 0, 0}};
    std::vector<cc::Vec3> coordinates(static_cast<std::size_t>(model.n_atoms), {0, 0, 0});
    const std::array<double, 4> ca_distances{6, 12, 18, 24};
    for (int r = 0; r < model.n_res; ++r) {
        coordinates[static_cast<std::size_t>(model.idx[static_cast<std::size_t>(r)].CA)] = {ca_distances[r], 0, 0};
    }
    cc::TargetScoreResult score = cc::score_target_binding(cc::view_target_grid(grid), config.target_binding,
                                                           model, coordinates);
    double accumulation = 0.0;
    for (double d : ca_distances) {
        accumulation += std::exp(-0.5 * std::pow(
            (d - config.target_binding.reward.radius) /
                config.target_binding.reward.sigma,
            2));
    }
    check_close(score.target_reward, -(1.0 - std::exp(-accumulation)), 1e-10,
                "target reward Gaussian shell and saturation");
    check_close(score.target_rep, 0.0, 1e-12, "zero target grid should have zero target repulsion");

    const std::vector<std::size_t> channels = cc::peptide_probe_channels(model, grid.probes);
    std::vector<int> atoms(static_cast<std::size_t>(model.n_atoms));
    std::iota(atoms.begin(), atoms.end(), 0);
    const std::vector<int> eligible = cc::reward_eligible_ca_atoms(model);
    const cc::TargetScoreResult threshold_count = cc::score_target_binding_subset(
        cc::view_target_grid(grid), config.target_binding, coordinates, channels, atoms, eligible,
        false, score.contacts.front() - 1e-12);
    check(threshold_count.contacts_above_threshold == 1,
          "contact strictly above the threshold should qualify");
    const cc::TargetScoreResult equality_count = cc::score_target_binding_subset(
        cc::view_target_grid(grid), config.target_binding, coordinates, channels, atoms, eligible,
        false, score.contacts.front());
    check(equality_count.contacts_above_threshold == 0,
          "contact equal to the threshold should not qualify");

    grid.target_ca.push_back({20, 0, 0});
    const cc::TargetScoreResult multiple = cc::score_target_binding(
        cc::view_target_grid(grid), config.target_binding, model, coordinates);
    check(multiple.contacts.size() == 2, "target reward should report one contact score per target");
    check_close(multiple.target_reward, -(multiple.contacts[0] + multiple.contacts[1]), 1e-12,
                "multiple target rewards should aggregate independently");
    grid.target_ca.resize(1);

    const std::size_t ca_channel = channels[static_cast<std::size_t>(model.idx[0].CA)];
    const std::size_t cells = grid.cell_count();
    std::fill(grid.values.begin() + static_cast<std::ptrdiff_t>(ca_channel * cells),
              grid.values.begin() + static_cast<std::ptrdiff_t>((ca_channel + 1) * cells), 2.0F);
    score = cc::score_target_binding(cc::view_target_grid(grid), config.target_binding, model, coordinates);
    accumulation = 0.0;
    for (double d : ca_distances) {
        accumulation += std::exp(-0.5 * std::pow(
            (d - config.target_binding.reward.radius) /
                config.target_binding.reward.sigma,
            2)) * std::exp(-2.0);
    }
    check_close(score.target_reward, -(1.0 - std::exp(-accumulation)), 1e-9, "soft target-repulsion reward gate");
    check(score.contact_count == 1, "target scoring should report the selected target count");

    cc::Config excluded_config = cc::parse_config_json(R"json({
      "sequence":["CYS","CYS","CYS","CYS"],
      "cyclization":{"type":"amide"},
      "disulfides":[[1,2],[3,4]]
    })json");
    cc::Model excluded_model = cc::build_model(excluded_config, asset_dir);
    try {
        (void)cc::reward_eligible_ca_atoms(excluded_model);
        check(false, "all disulfide CAs excluded from reward should fail validation");
    } catch (const std::exception&) {
    }
}

void test_target_cache_roundtrip_and_rebuild(const fs::path& asset_dir)
{
    const fs::path pdb = fs::temp_directory_path() / "cyclicchamp_target_cache.pdb";
    {
        std::ofstream out(pdb);
        out << target_pdb_atom("ATOM", 1, "CA", ' ', "ALA", "A", 1, "", 0, 0, 0, 1, "C") << '\n';
        out << target_pdb_atom("ATOM", 2, "N", ' ', "ALA", "A", 1, "", -1, 0, 0, 1, "N") << '\n';
    }
    const fs::path cache = fs::temp_directory_path() / "cyclicchamp_target_cache.ccgrid";
    fs::remove(cache);
    cc::Config config = cc::parse_config_json(R"json({
      "mode":"de_novo",
      "sequence":["ALA","ALA","ALA","ALA"],
      "target_binding":{
        "target_pdb":"unused",
        "target_residues":[{"chain":"A","residue":1}],
        "grid":{"bounds":{"min":[-2,-2,-2],"max":[2,2,2]}}
      }
    })json");
    cc::Model model = cc::build_model(config, asset_dir);
    cc::TargetGridCacheResult first = cc::load_or_build_target_grid(
        pdb, config.target_binding, model, asset_dir, &cache, false);
    check(first.rebuilt, "missing target cache should be built");
    check(fs::exists(cache), "target cache file should exist");
    cc::TargetGridData loaded = cc::read_target_grid_cache(cache, first.grid.cache_key);
    check(loaded.values == first.grid.values, "target cache float payload roundtrip");
    check(loaded.target_atoms.size() == first.grid.target_atoms.size(), "target cache atom metadata roundtrip");
    check(loaded.target_atoms.front().record_name == first.grid.target_atoms.front().record_name &&
              loaded.target_atoms.front().altloc == first.grid.target_atoms.front().altloc &&
              loaded.target_atoms.front().occupancy == first.grid.target_atoms.front().occupancy &&
              loaded.target_atoms.front().b_factor == first.grid.target_atoms.front().b_factor,
          "target cache should preserve PDB output metadata");
    const std::vector<char> metadata_bytes = cc::encode_target_grid_metadata(first.grid);
    const cc::TargetGridData transported = cc::decode_target_grid_metadata(metadata_bytes);
    check(transported.cache_key == first.grid.cache_key &&
              transported.target_atoms.size() == first.grid.target_atoms.size() &&
              transported.target_residues.size() == first.grid.target_residues.size() &&
              transported.target_residues.front().chain == first.grid.target_residues.front().chain &&
              transported.target_residues.front().residue == first.grid.target_residues.front().residue &&
              transported.target_ca.size() == first.grid.target_ca.size() &&
              transported.probes.size() == first.grid.probes.size(),
          "shared cache/MPI metadata codec should round-trip all target-grid metadata");
    try {
        (void)cc::read_target_grid_cache(cache, first.grid.cache_key + 1);
        check(false, "target cache key mismatch should be rejected");
    } catch (const std::exception&) {
    }
    loaded.warnings.push_back("persistent warning");
    cc::write_target_grid_cache(loaded, cache);
    cc::TargetGridData warning_loaded = cc::read_target_grid_cache(cache, loaded.cache_key);
    check(warning_loaded.warnings.back() == "persistent warning", "target cache warning persistence");

    {
        std::fstream corrupt(cache, std::ios::in | std::ios::out | std::ios::binary);
        corrupt.seekp(32);
        const char byte = '\x7f';
        corrupt.write(&byte, 1);
    }
    cc::TargetGridCacheResult rebuilt = cc::load_or_build_target_grid(
        pdb, config.target_binding, model, asset_dir, &cache, false);
    check(rebuilt.rebuilt, "corrupt target cache should be rebuilt");
    check(rebuilt.rebuild_reason.find("checksum") != std::string::npos ||
              rebuilt.rebuild_reason.find("key") != std::string::npos,
          "corrupt target cache should report its validation failure");
    (void)cc::read_target_grid_cache(cache, rebuilt.grid.cache_key);
    fs::remove(cache);
    fs::remove(pdb);
}

} // namespace
