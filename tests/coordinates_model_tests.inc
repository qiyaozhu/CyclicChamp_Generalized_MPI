// Model construction, coordinate building, topology, and residue metadata tests.
void test_model(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["GLY", "ALA", "ALA", "SAR", "PRO", "GLY"],
      "d_positions": [3],
      "cyclization": {"type": "amide", "thioether_res": null},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(model.n_res == 6, "model residue count");
    check(model.n_atoms > 0, "model atom count");
    check(model.cyclization_conect[0] >= 0 && model.cyclization_conect[1] >= 0, "cyclization conect");
    check(model.distances[static_cast<std::size_t>(model.idx[0].N)][static_cast<std::size_t>(model.idx[0].CA)] == 1,
          "topology distance");
}
void test_no_cyclization_mode(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "mode": "de_novo",
      "sequence": ["GLY", "ALA", "ALA", "GLY", "PRO", "GLY"],
      "cyclization": {"type": "none"},
      "write_pdb": true,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::validate_config(cfg);
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(!model.has_cyclization, "none cyclization should disable model closure");
    check(!model.is_thioether, "none cyclization should not be thioether");
    check(model.cyclization_conect[0] < 0 && model.cyclization_conect[1] < 0, "linear model should not have closure CONECT");
    check(model.distances[static_cast<std::size_t>(model.idx.back().C)]
                         [static_cast<std::size_t>(model.idx.front().N)] != 1,
          "linear topology should not connect C terminus to N terminus");
    check(model.distances[static_cast<std::size_t>(model.idx[0].C)]
                         [static_cast<std::size_t>(model.idx[1].N)] == 1,
          "linear topology should keep internal peptide bonds");

    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(!core.has_cyclization, "none cyclization should disable runtime closure");
    check(!core.compute_cyc, "none cyclization should disable closure scoring");
    check(core.weights.cyc == 0.0, "none cyclization should zero effective closure weight");

    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    check(std::abs(geom.cyc) < 1e-14, "linear coordinate builder should not compute closure score");
    check(static_cast<int>(coordinates.size()) == model.n_atoms, "linear coordinate count");
    for (const cc::Vec3& xyz : coordinates) {
        check(std::isfinite(xyz.x) && std::isfinite(xyz.y) && std::isfinite(xyz.z),
              "linear coordinates should be finite");
    }

    const fs::path pdb_path = fs::temp_directory_path() / "cyclicchamp_linear_unit.pdb";
    cc::write_pdb(coordinates, model, pdb_path);
    std::ifstream in(pdb_path);
    check(static_cast<bool>(in), "linear PDB should be readable");
    std::string pdb;
    std::string line;
    while (std::getline(in, line)) pdb += line + '\n';
    fs::remove(pdb_path);
    check(pdb.find("CONECT") == std::string::npos, "linear PDB should not write cyclization CONECT");
}

void test_public_residue_resolution(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["BMT", "LMA", "VAL", "SAR", "PRO", "CYS"],
      "d_positions": [1, 3],
      "n_methyl_positions": [1, 2],
      "backbone_fallback": {"BMT": "THR", "LMA": "ALA"},
      "cyclization": {"type": "amide", "thioether_res": null},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    check(model.sequence[0] == "DNALA", "D N-methyl fallback internal template");
    check(model.sequence[1] == "NALA", "N-methyl fallback internal template");
    check(model.sequence[2] == "DALA", "D alpha fallback internal template");
    check(model.output_sequence[0] == "BMT", "noncanonical D PDB name is preserved");
    check(model.output_sequence[2] == "DVA", "canonical D PDB name uses Rosetta code");
    check(model.residues[2].rama_template == "VAL", "VAL Rama identity");
    check(model.residues[2].rama_mirror, "D VAL Rama mirroring");
    check(model.residues[2].omega_table == "valile", "VAL omega table");

    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(core.omega.table_code[2] == 3, "VAL/ILE omega table code");
    check(core.rama.mirror[2] != 0, "D VAL runtime Rama mirror");
}

cc::Config cyclosporine_diagnostic_config()
{
    return cc::parse_config_json(R"json({
      "sequence": ["ALA", "LEU", "LEU", "VAL", "BMT", "LMA", "SAR", "LEU", "VAL", "LEU", "ALA"],
      "d_positions": [1],
      "n_methyl_positions": [2, 3, 4, 5, 8, 10],
      "backbone_fallback": {"BMT": "THR", "LMA": "ALA"},
      "cyclization": {"type": "amide", "thioether_res": null},
      "disulfides": [],
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1,
      "seed": 2026,
      "verbose": false
    })json");
}

void test_cyclosporine_rama_metadata(const fs::path& asset_dir)
{
    cc::Config cfg = cyclosporine_diagnostic_config();
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    (void)core;
    check(model.n_res == 11, "cyclosporine residue count");
    check(model.residues[0].rama_mirror, "D ALA should mirror Rama angles");
    check(model.residues[4].backbone_name == "THR", "BMT should use THR backbone fallback");
    check(model.residues[4].rama_template == "NALA", "N-methyl BMT should use NALA Rama template");
    check(model.residues[5].backbone_name == "ALA", "LMA should use ALA backbone fallback");
    check(model.residues[5].rama_template == "ALA", "non-N-methyl LMA should use ALA Rama template");
    const std::vector<std::string> expected_templates{
        "ALA", "NALA", "NALA", "NALA", "NALA", "ALA", "SAR", "NALA", "VAL", "NALA", "ALA"};
    const std::vector<int> expected_prepro{1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0};
    const std::vector<std::string> expected_sources{
        "prepro.ramaProb",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_prepro_MP2_RosettaQM.rama",
        "NMe_ALA_MP2_RosettaQM.rama",
        "prepro.ramaProb",
        "sarcosine_ramatable_prepro_MM.txt",
        "NMe_ALA_MP2_RosettaQM.rama",
        "prepro.ramaProb",
        "NMe_ALA_MP2_RosettaQM.rama",
        "all.ramaProb"};
    const std::vector<std::string> expected_resnames{
        "ALA", "NMe_ALA", "NMe_ALA", "NMe_ALA", "NMe_ALA", "ALA",
        "GENERIC_NMETHYLGLYCINE_AA", "NMe_ALA", "VAL", "NMe_ALA", "ALA"};
    for (int r = 0; r < model.n_res; ++r) {
        const bool next_is_prepro_trigger = model.residues[static_cast<std::size_t>((r + 1) % model.n_res)].is_prepro_trigger;
        const auto idx = static_cast<std::size_t>(r);
        check(model.residues[idx].rama_template == expected_templates[idx],
              "cyclosporine Rama template should match MATLAB residue model");
        check(static_cast<int>(next_is_prepro_trigger) == expected_prepro[idx],
              "Rama prepro table should be selected from next residue trigger");
        const std::string table = "rama_prepro_" + model.residues[idx].rama_template +
                                  (expected_prepro[idx] ? "_prepro.table" : "_normal.table");
        const fs::path table_path = asset_dir / "RamaMap" / table;
        check(read_rama_text_field(table_path, "source_file") == expected_sources[idx],
              "cyclosporine Rama source files should match MATLAB/Rosetta tables");
        check(read_rama_text_field(table_path, "resname") == expected_resnames[idx],
              "cyclosporine Rama source residue names should match MATLAB/Rosetta tables");
        const std::string rama_template = model.residues[idx].rama_template;
        const double expected_cutoff = (rama_template == "NALA" || rama_template == "DNALA") ? 6.0 : 12.0;
        check(std::abs(read_rama_cutoff(table_path) - expected_cutoff) < 1e-14,
              "cyclosporine Rama allowed cutoffs should match MATLAB tables");
    }
}

void test_rama_by_residue_sum(const fs::path& asset_dir)
{
    cc::Config cfg = cyclosporine_diagnostic_config();
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state;
    state.phi.resize(static_cast<std::size_t>(model.n_res));
    state.psi.resize(static_cast<std::size_t>(model.n_res));
    for (int r = 0; r < model.n_res; ++r) {
        const auto idx = static_cast<std::size_t>(r);
        check(!core.rama.allowed_i[idx].empty(), "Rama allowed phi bins should not be empty");
        check(!core.rama.allowed_j[idx].empty(), "Rama allowed psi bins should not be empty");
        const int i = core.rama.allowed_i[idx].front();
        const int j = core.rama.allowed_j[idx].front();
        state.phi[idx] = core.rama.phi_grid[static_cast<std::size_t>(r * 36 + i)];
        state.psi[idx] = core.rama.psi_grid[static_cast<std::size_t>(r * 36 + j)];
    }
    const std::vector<double> by_residue = cc::rama_score_by_residue(state, core);
    const double summed = std::accumulate(by_residue.begin(), by_residue.end(), 0.0);
    const double total = cc::rama_score_state(state, core);
    check(by_residue.size() == static_cast<std::size_t>(model.n_res), "per-residue Rama vector length");
    check(std::abs(summed - total) < 1e-9, "per-residue Rama should sum to total Rama");
}

void test_disulfide_spline_assets(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["CYS", "GLY", "ALA", "CYS", "GLY", "ALA"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "disulfides": [[1, 4]],
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    check(core.compute_disulfide, "disulfide scoring should be active");
    check(std::isfinite(core.disulfide.CaCbCb.eval(90.0)), "CaCbCb spline eval finite");
    check(std::isfinite(core.disulfide.CaCbCbCa.eval(180.0)), "CaCbCbCa spline eval finite");
    check(std::isfinite(core.disulfide.NCaCaC.eval(180.0)), "NCaCaC spline eval finite");
}

void test_middle_root_coordinate_builder(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["SAR", "ALA", "GLY", "PRO", "CYS", "ALA", "GLY", "ALA", "PRO", "CYS", "ALA"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);

    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    const int root = core.n_res / 2;
    check(root == 5, "11-residue peptide should use residue 6 as middle root");
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "middle-root N should be at origin");

    ForwardReferenceBackbone reference = build_forward_reference_amide_backbone(state, core);
    check_close(geom.cyc, reference.geom.cyc, 1e-9,
                "middle-root closure score should match the forward reference closure");
    for (int r = 0; r < core.n_res; ++r) {
        for (int atom : {core.N[r], core.CA[r], core.C[r]}) {
            const cc::Vec3 expected = mat_transpose_vec_test(
                reference.root_frame,
                sub(reference.coordinates[static_cast<std::size_t>(atom)], reference.root_N));
            check_close(distance(coordinates[static_cast<std::size_t>(atom)], expected), 0.0, 1e-9,
                        "middle-root backbone coordinates should match the forward reference after frame alignment");
        }
    }
}

void test_middle_root_even_residue_count(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "GLY", "ALA", "GLY", "ALA", "GLY", "ALA", "GLY", "ALA", "GLY"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;
    const int root = core.n_res / 2;
    check(root == 5, "10-residue peptide should use residue 6 as upper-middle root");
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "even middle-root N should be at origin");
}

void test_middle_root_preserves_internal_torsions(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "GLY", "PRO", "ALA", "CYS", "SAR", "ALA", "GLY"],
      "cyclization": {"type": "amide", "thioether_res": null},
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);
    (void)geom;

    for (int r = 0; r < core.n_res; ++r) {
        const cc::Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
        const cc::Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
        const cc::Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
        check_close(distance(N, CA), core.geom.NCa[r], 1e-10, "N-CA length");
        check_close(distance(CA, C), core.geom.CaC[r], 1e-10, "CA-C length");
        check_close(angle3(N, CA, C), core.geom.NCaC[r], 1e-10, "N-CA-C angle");
        if (r > 0) {
            const cc::Vec3 Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];
            check_close(distance(Cprev, N), core.geom.CN[r - 1], 1e-10, "C-N length");
            check_close(angle3(Cprev, N, CA), core.geom.CNCa[r], 1e-10, "C-N-CA angle");
            check_angle_close(-torsion4(Cprev, N, CA, C), state.phi[static_cast<std::size_t>(r)], 1e-10, "phi torsion");
        }
        if (r < core.n_res - 1) {
            const cc::Vec3 Nnext = coordinates[static_cast<std::size_t>(core.N[r + 1])];
            const cc::Vec3 CAnext = coordinates[static_cast<std::size_t>(core.CA[r + 1])];
            check_close(angle3(CA, C, Nnext), core.geom.CaCN[r], 1e-10, "CA-C-N angle");
            check_angle_close(-torsion4(N, CA, C, Nnext), state.psi[static_cast<std::size_t>(r)], 1e-10, "psi torsion");
            check_angle_close(-torsion4(CA, C, Nnext, CAnext), state.omega[static_cast<std::size_t>(r + 1)], 1e-10,
                              "omega torsion");
        }
    }
}

void test_middle_root_thioether_coordinate_builder(const fs::path& asset_dir)
{
    cc::Config cfg = cc::parse_config_json(R"json({
      "sequence": ["ALA", "PRO", "GLY", "SAR", "GLY", "ALA", "PRO", "GLY", "CYS"],
      "d_positions": [6, 7],
      "n_methyl_positions": [6],
      "cyclization": {"type": "thioether", "thioether_res": 9},
      "disulfides": [],
      "criteria": {"hbond_count": 0},
      "write_pdb": false,
      "num_trajectories": 1,
      "steps": 1
    })json");
    cc::Model model = cc::build_model(cfg, asset_dir);
    cc::Runtime core = cc::build_runtime(model, cfg, asset_dir);
    cc::State state = fixed_coordinate_test_state(core);
    auto [coordinates, geom] = cc::build_general_coordinates(state, core);

    const int root = core.n_res / 2;
    check_close(distance(coordinates[static_cast<std::size_t>(core.N[root])], {0, 0, 0}), 0.0, 1e-12,
                "thioether middle-root N should be at origin");
    check_close(distance(coordinates[static_cast<std::size_t>(core.linker_CO)],
                         coordinates[static_cast<std::size_t>(core.N[0])]),
                core.linker_CoN, 1e-10, "thioether CO-N1 length");
    check_close(distance(coordinates[static_cast<std::size_t>(core.linker_CP2)],
                         coordinates[static_cast<std::size_t>(core.linker_CO)]),
                core.linker_CpCo, 1e-10, "thioether CP2-CO length");
    check_close(distance(geom.virtual_S, coordinates[static_cast<std::size_t>(core.linker_CP2)]),
                core.linker_SCp, 1e-10, "thioether virtual S-CP2 length");
    check(std::isfinite(geom.cyc), "thioether middle-root closure should be finite");

    for (int r = 0; r < core.n_res; ++r) {
        const cc::Vec3 N = coordinates[static_cast<std::size_t>(core.N[r])];
        const cc::Vec3 CA = coordinates[static_cast<std::size_t>(core.CA[r])];
        const cc::Vec3 C = coordinates[static_cast<std::size_t>(core.C[r])];
        check_close(distance(N, CA), core.geom.NCa[r], 1e-10, "thioether N-CA length");
        check_close(distance(CA, C), core.geom.CaC[r], 1e-10, "thioether CA-C length");
        if (r > 0) {
            const cc::Vec3 Cprev = coordinates[static_cast<std::size_t>(core.C[r - 1])];
            check_close(distance(Cprev, N), core.geom.CN[r - 1], 1e-10, "thioether C-N length");
        }
    }
}

void test_closing_omega_from_coordinates()
{
    cc::Runtime core;
    core.n_res = 2;
    core.CA = {0, 3};
    core.C = {4, 1};
    core.N = {2, 5};

    std::vector<cc::Vec3> coordinates(6);
    coordinates[3] = {0.0, 1.0, 0.0};   // last CA
    coordinates[1] = {0.0, 0.0, 0.0};   // last C
    coordinates[2] = {1.0, 0.0, 0.0};   // first N
    coordinates[0] = {1.0, -1.0, 0.0};  // first CA, trans
    double omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(std::abs(omega) - cc::kPi) < 1e-14, "closing omega trans");

    coordinates[0] = {1.0, 1.0, 0.0}; // first CA, cis
    omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(omega) < 1e-14, "closing omega cis");

    coordinates[0] = {1.0, 0.0, 1.0}; // non-planar case checks the sign convention
    omega = cc::amide_closing_omega_from_coordinates(coordinates, core);
    check(std::abs(omega - 0.5 * cc::kPi) < 1e-14, "closing omega sign");
}
