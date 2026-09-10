// Configuration parsing, validation, defaults, and deterministic seed tests.
void test_wrap_angle()
{
    check(std::abs(cc::wrap_angle(0.0)) < 1e-14, "wrap_angle(0)");
    check(std::abs(cc::wrap_angle(cc::kPi) + cc::kPi) < 1e-14, "wrap_angle(pi)");
    check(cc::wrap_angle(10.0 * cc::kPi + 0.25) > 0.24, "wrap_angle large positive");
}

void test_seed()
{
    const auto a = cc::derive_trajectory_seed(1234, 1);
    const auto b = cc::derive_trajectory_seed(1234, 2);
    const auto c = cc::derive_trajectory_seed(1234, 1);
    const auto d = cc::derive_stream_trajectory_seed(1234, 1, 1);
    check(a != b, "trajectory seeds must differ");
    check(a == c, "trajectory seeds must be deterministic");
    check(a != d, "stream trajectory seeds must differ from energy seeds");
    check(d == cc::derive_stream_trajectory_seed(1234, 1, 1), "stream trajectory seeds must be deterministic");
}

void test_config_defaults()
{
    cc::Config cfg = cc::parse_config_json("{}");
    check(cfg.sequence.size() == 7, "default sequence length");
    check(cfg.num_trajectories == 10, "default trajectories");
    check(!cfg.write_trajectory, "trajectory writing should be disabled by default");
    check(std::abs(cfg.weights.rama - 0.2) < 1e-14, "default Rama weight");
    check(std::abs(cfg.weights.disulfide - 12.0) < 1e-14, "default disulfide weight");
    check(std::abs(cfg.weights.target_reward - 10.0) < 1e-14, "default target reward weight");
    check_close(cfg.schedule.t0_coeff_target_reward, 2.0, 1e-14,
                "default target reward temperature coefficient");
    check(!cfg.target_binding_configured, "target binding should be absent by default");
    check_close(cfg.target_binding.required_contact_fraction, 0.7, 1e-14,
                "default target contact fraction criterion");
    check_close(cfg.target_binding.contact_strength_threshold, 0.7, 1e-14,
                "default target contact saturation threshold");
    check(std::abs(cfg.target_binding.grid.spacing - 1.0) < 1e-14, "default target grid spacing");
    check(std::abs(cfg.target_binding.grid.padding - 15.0) < 1e-14, "default target grid padding");
    check(std::abs(cfg.target_binding.grid.sidechain_scale - 0.5) < 1e-14, "default target sidechain scale");
    check(std::abs(cfg.target_binding.grid.boundary_margin - 2.0) < 1e-14, "default target boundary margin");
    check(std::abs(cfg.target_binding.grid.boundary_edge_penalty - 50.0) < 1e-14,
          "default target boundary penalty");
    check(cfg.target_binding.placement.steps == 10000, "default target placement steps");
    check(std::abs(cfg.target_binding.placement.temperature - 5.0) < 1e-14,
          "default target placement temperature");
    check(cfg.target_binding.placement.max_attempts == 1, "default target placement attempts");
    check_close(cfg.target_binding.reward.radius, 8.5, 1e-14,
                "default target reward radius");
    check_close(cfg.target_binding.reward.sigma, 1.5, 1e-14,
                "default target reward sigma");
    check_close(cfg.target_binding.placement.required_contact_fraction, 0.7, 1e-14,
                "default placement contact fraction");
    check_close(cfg.target_binding.placement.contact_strength_threshold, 0.7, 1e-14,
                "default placement contact threshold");
    check(std::abs(cfg.target_binding.placement.translation_k0 - 1.0) < 1e-14,
          "default target placement translation radius");
    check(std::abs(cfg.target_binding.placement.rotation_k0 - deg2rad_test(5.0)) < 1e-14,
          "default target placement rotation radius");
    check(std::abs(cfg.target_binding.placement.move_probabilities.torsion - 0.3) < 1e-14,
          "default target torsion move probability");
    check(std::abs(cfg.target_binding.placement.move_probabilities.translation - 0.35) < 1e-14,
          "default target translation move probability");
    check(std::abs(cfg.target_binding.placement.move_probabilities.rotation - 0.35) < 1e-14,
          "default target rotation move probability");
    check(std::abs(cfg.schedule.phi_psi_k0 - deg2rad_test(20.0)) < 1e-14, "default phi/psi proposal radius");
    check(std::abs(cfg.schedule.omega_k0 - deg2rad_test(3.0)) < 1e-14, "default omega proposal radius");
    check(std::abs(cfg.schedule.omega_nsub_k0 - deg2rad_test(5.0)) < 1e-14,
          "default N-sub omega proposal radius");
    check(std::abs(cfg.rama_cutoff - 12.0) < 1e-14, "default Rama cutoff");
    check(std::abs(cfg.rama_cutoff_methyl - 4.0) < 1e-14, "default N-methyl Rama cutoff");
    check(cfg.criteria.disulfide.has_value(), "criteria disulfide default");
    check(!cfg.perturbation_configured, "perturbation should be absent by default");
    check(std::abs(cfg.perturbation.initial_torsion_perturb - 10.0) < 1e-14,
          "default initial perturbation angle");
    check(!cfg.perturbation.rmsd, "RMSD should be disabled when omitted");

    cc::Config custom = cc::parse_config_json(R"json({
      "rama_cutoff": 8,
      "rama_cutoff_methyl": 4,
      "write_trajectory": true
    })json");
    check(std::abs(custom.rama_cutoff - 8.0) < 1e-14, "explicit Rama cutoff");
    check(std::abs(custom.rama_cutoff_methyl - 4.0) < 1e-14, "explicit N-methyl Rama cutoff");
    check(custom.write_trajectory, "write_trajectory parse");

    cc::Config schedule_degrees = cc::parse_config_json(R"json({
      "schedule": {
        "phi_psi_k0": 10,
        "omega_k0": 2,
        "omega_nsub_k0": 4,
        "thioether_chi_k0": 15,
        "t0_coeff": {"target_reward": 4}
      }
    })json");
    check(std::abs(schedule_degrees.schedule.phi_psi_k0 - deg2rad_test(10.0)) < 1e-14,
          "schedule phi/psi move radius should parse as degrees");
    check(std::abs(schedule_degrees.schedule.omega_k0 - deg2rad_test(2.0)) < 1e-14,
          "schedule omega move radius should parse as degrees");
    check(std::abs(schedule_degrees.schedule.omega_nsub_k0 - deg2rad_test(4.0)) < 1e-14,
          "schedule N-sub omega move radius should parse as degrees");
    check(schedule_degrees.schedule.thioether_chi_k0.has_value(), "schedule thioether chi radius parse");
    check(std::abs(*schedule_degrees.schedule.thioether_chi_k0 - deg2rad_test(15.0)) < 1e-14,
          "schedule thioether chi move radius should parse as degrees");
    check_close(schedule_degrees.schedule.t0_coeff_target_reward, 4.0, 1e-14,
                "target reward temperature coefficient parse");
    cc::Config null_thioether_radius = cc::parse_config_json(
        R"json({"schedule":{"thioether_chi_k0":null}})json");
    check(!null_thioether_radius.schedule.thioether_chi_k0,
          "explicit null thioether chi radius should retain its automatic default");

    auto expect_invalid = [](const char* text) {
        try {
            cc::Config invalid = cc::parse_config_json(text);
            cc::validate_config(invalid);
            check(false, "invalid Rama cutoff should be rejected");
        } catch (const std::exception&) {
        }
    };
    expect_invalid(R"json({"rama_cutoff": 0})json");
    expect_invalid(R"json({"rama_cutoff": 13})json");
    expect_invalid(R"json({"rama_cutoff_methyl": 0})json");
    expect_invalid(R"json({"rama_cutoff_methyl": 13})json");

    auto expect_invalid_target_criteria = [](const char* text) {
        try {
            cc::Config invalid = cc::parse_config_json(text);
            cc::validate_config(invalid);
            check(false, "invalid target contact criterion should be rejected");
        } catch (const std::exception&) {
        }
    };
    expect_invalid_target_criteria(R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"criteria":{"required_contact_fraction":-0.1}}})json");
    expect_invalid_target_criteria(R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"criteria":{"required_contact_fraction":1}}})json");
    expect_invalid_target_criteria(R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"criteria":{"contact_strength_threshold":-0.1}}})json");
    expect_invalid_target_criteria(R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"criteria":{"contact_strength_threshold":1}}})json");
    expect_invalid_target_criteria(
        R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"placement":{"criteria":{"required_contact_fraction":-0.1}}}})json");
    expect_invalid_target_criteria(
        R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"placement":{"criteria":{"required_contact_fraction":1}}}})json");
    expect_invalid_target_criteria(
        R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"placement":{"criteria":{"contact_strength_threshold":-0.1}}}})json");
    expect_invalid_target_criteria(
        R"json({"mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"placement":{"criteria":{"contact_strength_threshold":1}}}})json");

    try {
        cc::Config invalid = cc::parse_config_json(R"json({"mode":"native_perturbation","perturbation": {}})json");
        cc::validate_config(invalid);
        check(false, "perturbation should require native_pdb");
    } catch (const std::exception&) {
    }

    cc::Config perturb = cc::parse_config_json(R"json({
      "mode": "native_perturbation",
      "num_trajectories": 4,
      "steps": 12,
      "schedule": {"phi_psi_k0": 15},
      "perturbation": {
        "native_pdb": "native.pdb",
        "initial_torsion_perturb": 7.5,
        "rmsd": {"weight": 55, "maximum": 0.8}
      }
    })json");
    cc::validate_config(perturb);
    check(perturb.mode == cc::RunMode::NativePerturbation, "native perturbation mode parse");
    check(perturb.num_trajectories == 4, "top-level trajectory parse");
    check(perturb.steps == 12, "top-level steps parse");
    check(std::abs(perturb.perturbation.initial_torsion_perturb - 7.5) < 1e-14,
          "initial perturbation angle parse");
    check(std::abs(perturb.schedule.phi_psi_k0 - deg2rad_test(15.0)) < 1e-14,
          "perturbation phi/psi move radius parse");
    check(perturb.perturbation.rmsd &&
              std::abs(perturb.perturbation.rmsd->weight - 55.0) < 1e-14,
          "perturbation RMSD weight parse");
    check(perturb.perturbation.rmsd &&
              std::abs(perturb.perturbation.rmsd->maximum - 0.8) < 1e-14,
          "perturbation RMSD criterion parse");

    cc::Config default_rmsd = cc::parse_config_json(R"json({
      "mode": "native_perturbation",
      "perturbation": {"native_pdb": "native.pdb", "rmsd": {}}
    })json");
    cc::validate_config(default_rmsd);
    check(default_rmsd.perturbation.rmsd.has_value(),
          "RMSD should be enabled when its object is present");
    check_close(default_rmsd.perturbation.rmsd->weight, 300.0, 1e-14,
                "default RMSD weight");
    check_close(default_rmsd.perturbation.rmsd->maximum, 2.0, 1e-14,
                "default RMSD maximum");

    cc::Config mapped = cc::parse_config_json(R"json({
      "mode":"amide_to_thioether_perturbation",
      "sequence":["TRP","VAL","GLU","VAL","HIS","GLY","GLU","LYS","PHE","LYS","VAL","CYS"],
      "cyclization":{"type":"thioether","thioether_res":12},
      "perturbation":{
        "native_pdb":"native.pdb"
      }
    })json");
    cc::validate_config(mapped);
    check(mapped.mode == cc::RunMode::AmideToThioetherPerturbation,
          "amide-to-thioether source topology parse");
    check(!mapped.perturbation.rmsd, "omitted RMSD object should disable RMSD");

    cc::Config reverse_mapped = cc::parse_config_json(R"json({
      "mode":"thioether_to_amide_perturbation",
      "sequence":["ALA","ALA","ALA","ALA","ALA","ALA"],
      "cyclization":{"type":"amide"},
      "perturbation":{"native_pdb":"native.pdb","rmsd":{}}
    })json");
    cc::validate_config(reverse_mapped);
    check(reverse_mapped.mode == cc::RunMode::ThioetherToAmidePerturbation,
          "thioether-to-amide source topology parse");
    check(reverse_mapped.sequence_explicit,
          "thioether-to-amide output sequence must be recorded as explicit");
    check(reverse_mapped.perturbation.rmsd.has_value(),
          "reverse topology conversion should use the common optional RMSD settings");
    check(cc::resolved_config_json(reverse_mapped).find(
              "\"mode\": \"thioether_to_amide_perturbation\"") != std::string::npos,
          "resolved configuration should serialize the reverse topology mode");

    try {
        cc::Config invalid = cc::parse_config_json(R"json({
          "sequence":["ALA","ALA","ALA","ALA","CYS"],
          "cyclization":{"type":"thioether","thioether_res":5},
          "mode":"native_perturbation",
          "perturbation":{"native_pdb":"native.pdb","fixed_backbone_residues":[2,4]}
        })json");
        check(false, "obsolete fixed backbone residues should be rejected");
    } catch (const std::exception&) {
    }

    cc::Config combined = perturb;
    combined.target_binding_configured = true;
    combined.target_binding.target_residues = {{"A", 1, ""}};
    cc::validate_config(combined);
    check(cc::target_structure_pdb(combined) == "native.pdb",
          "target-bound perturbation must use perturbation.native_pdb");
    check(cc::target_structure_chain(combined) == "A",
          "target-bound perturbation must read target chain A");

    cc::Config target = cc::parse_config_json(R"json({
      "mode": "de_novo",
      "target_binding": {
        "target_pdb": "target.pdb",
        "target_residues": [
          {"chain":"A", "residue":17},
          {"chain":"B", "residue":42, "insertion_code":"A"}
        ],
        "grid": {
          "spacing":0.5, "padding":8, "sidechain_scale":0.4,
          "boundary_margin":3, "boundary_edge_penalty":60,
          "bounds":{"min":[-1,-2,-3], "max":[4,5,6]}
        },
        "reward": {"radius":7, "sigma":1.5, "saturation_scale":2, "gate_center":0.8, "gate_width":0.3},
        "criteria":{"required_contact_fraction":0.65,"contact_strength_threshold":0.75},
        "placement": {"steps":20, "temperature":4, "max_attempts":3,
          "criteria":{"required_contact_fraction":0.4,"contact_strength_threshold":0.55},
          "translation_k0":2, "rotation_k0":12,
          "move_probabilities":{"torsion":0.2,"translation":0.4,"rotation":0.4}}
      },
      "weights":{"target_reward":12}
    })json");
    cc::validate_config(target);
    check(target.target_binding.target_residues.size() == 2, "target residue selector parse");
    check(target.target_binding.target_residues[1].insertion_code == "A", "target insertion code parse");
    check(target.target_binding.grid.bounds.has_value(), "explicit target bounds parse");
    check_close((*target.target_binding.grid.bounds)[0].y, -2.0, 1e-14, "target bounds min parse");
    check_close(target.target_binding.reward.gate_width, 0.3, 1e-14, "target reward settings parse");
    check(target.target_binding.placement.steps == 20, "target placement steps parse");
    check_close(target.target_binding.placement.rotation_k0, deg2rad_test(12.0), 1e-14,
                "target placement rotation should parse as degrees");
    check_close(target.target_binding.placement.move_probabilities.translation, 0.4, 1e-14,
                "target placement move probability parse");
    check_close(target.target_binding.placement.required_contact_fraction, 0.4, 1e-14,
                "placement contact fraction parse");
    check_close(target.target_binding.placement.contact_strength_threshold, 0.55, 1e-14,
                "placement contact threshold parse");
    check_close(target.weights.target_reward, 12.0, 1e-14, "target reward weight parse");
    check_close(target.target_binding.required_contact_fraction, 0.65, 1e-14,
                "target contact fraction criterion parse");
    check_close(target.target_binding.contact_strength_threshold, 0.75, 1e-14,
                "target contact threshold criterion parse");

    try {
        cc::Config invalid = cc::parse_config_json(R"json({
          "mode":"de_novo","target_binding":{"target_pdb":"x","target_residues":[{"chain":"A","residue":1}],"placement":{"move_probabilities":{
            "torsion":0.3,"translation":0.3,"rotation":0.3}}}
        }})json");
        cc::validate_config(invalid);
        check(false, "target move probabilities that do not sum to one should be rejected");
    } catch (const std::exception&) {
    }

    auto expect_rejected_with = [](const char* text, const std::string& expected_message) {
        bool rejected = false;
        std::string message;
        try {
            cc::Config invalid = cc::parse_config_json(text);
            cc::validate_config(invalid);
        } catch (const std::exception& error) {
            rejected = true;
            message = error.what();
        }
        check(rejected, "invalid configuration should be rejected");
        check(message.find(expected_message) != std::string::npos,
              "configuration error should identify the unsupported key or value");
    };
    expect_rejected_with(R"json({"unknown_option":1})json",
                         "Unsupported JSON key: unknown_option");
    expect_rejected_with(R"json({"schedule":{"t0_coeff":{"rmsd":1}}})json",
                         "Unsupported JSON key: schedule.t0_coeff.rmsd");
    expect_rejected_with(
        R"json({"target_binding":{"target_residues":[{"chain":"A","residue":1,"typo":0}]}})json",
        "Unsupported JSON key: target_binding.target_residues[0].typo");
    expect_rejected_with(R"json({"criteria":{"target_reward":-1}})json",
                         "Unsupported JSON key: criteria.target_reward");
    expect_rejected_with(
        R"json({"mode":"native_perturbation","perturbation":{"native_pdb":"native.pdb","native_chain":"B"}})json",
        "Unsupported JSON key: perturbation.native_chain");
    expect_rejected_with(
        R"json({"mode":"native_perturbation","perturbation":{"native_pdb":"native.pdb"},"target_binding":{"target_pdb":"other.pdb","target_residues":[{"chain":"A","residue":1}]}})json",
        "target_binding.target_pdb is not valid in perturbation modes");
    expect_rejected_with(
        R"json({"mode":"amide_to_thioether_perturbation","sequence":["ALA","ALA","CYS"],"cyclization":{"type":"thioether","thioether_res":3},"perturbation":{"native_pdb":"native.pdb"},"target_binding":{"target_residues":[{"chain":"B","residue":1}]}})json",
        "perturbation target residues must select chain A");
    expect_rejected_with(
        R"json({"mode":"thioether_to_amide_perturbation","cyclization":{"type":"amide"},"perturbation":{"native_pdb":"native.pdb"}})json",
        "requires an explicit output sequence");
    expect_rejected_with(
        R"json({"mode":"thioether_to_amide_perturbation","sequence":["ALA","ALA","ALA","ALA"],"cyclization":{"type":"thioether","thioether_res":4},"perturbation":{"native_pdb":"native.pdb"}})json",
        "requires amide cyclization");
    expect_rejected_with(
        R"json({"mode":"thioether_to_amide_perturbation","sequence":["ALA","ALA","ALA","ALA"],"cyclization":{"type":"amide","thioether_res":4},"perturbation":{"native_pdb":"native.pdb"}})json",
        "cyclization.thioether_res is not valid");
    expect_rejected_with(R"json({"mode":"de_novo","cyclization":{"type":"linear"}})json",
                         "cyclization.type must be amide, thioether, or none");
}

void test_mode_matrix_and_cli_overrides()
{
    const std::array<const char*, 4> mode_configs{{
        R"json({"mode":"de_novo","sequence":["ALA","ALA","ALA"]})json",
        R"json({"mode":"native_perturbation","sequence":["ALA","ALA","ALA"],"perturbation":{"native_pdb":"native.pdb"}})json",
        R"json({"mode":"amide_to_thioether_perturbation","sequence":["ALA","ALA","CYS"],"cyclization":{"type":"thioether","thioether_res":3},"perturbation":{"native_pdb":"native.pdb"}})json",
        R"json({"mode":"thioether_to_amide_perturbation","sequence":["ALA","ALA","ALA","ALA"],"cyclization":{"type":"amide"},"perturbation":{"native_pdb":"native.pdb"}})json",
    }};
    for (const char* text : mode_configs) {
        cc::Config standalone = cc::parse_config_json(text);
        cc::validate_config(standalone);
        cc::Config target_bound = standalone;
        target_bound.target_binding_configured = true;
        target_bound.target_binding.target_residues = {{"A", 1, ""}};
        if (!cc::is_perturbation_mode(target_bound.mode)) {
            target_bound.target_binding.target_pdb = "target.pdb";
        }
        cc::validate_config(target_bound);
        check(cc::target_structure_pdb(target_bound) ==
                  (cc::is_perturbation_mode(target_bound.mode)
                       ? target_bound.perturbation.native_pdb
                       : target_bound.target_binding.target_pdb),
              "each mode must resolve exactly one target structure");
        if (cc::is_perturbation_mode(target_bound.mode)) {
            target_bound.target_binding.placement_configured = true;
            try {
                cc::validate_config(target_bound);
                check(false, "perturbation mode must reject target placement");
            } catch (const std::exception&) {
            }
        }
    }

    cc::Config de_novo_target = cc::parse_config_json(mode_configs[0]);
    de_novo_target.target_binding_configured = true;
    de_novo_target.target_binding.target_pdb = "target.pdb";
    de_novo_target.target_binding.target_residues = {{"A", 1, ""}};
    de_novo_target.target_binding.placement_configured = true;
    cc::validate_config(de_novo_target);

    cc::Config overridden = cc::parse_config_json(mode_configs[1]);
    cc::CliOptions cli;
    cli.num_trajectories = 17;
    cli.steps = 23;
    cli.seed = 99;
    cli.outdir = "cli-output";
    cli.asset_dir = "cli-assets";
    cc::apply_cli_overrides(overridden, cli);
    check(overridden.num_trajectories == 17 && overridden.steps == 23 &&
              overridden.seed == 99 && overridden.outdir == "cli-output" &&
              overridden.asset_dir == "cli-assets",
          "CLI run controls should override every workflow through the common config");
}
