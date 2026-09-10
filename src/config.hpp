// Defines the configuration entry points used by both executables. These functions parse user input,
// resolve overrides and paths, validate one coherent workflow, and render the effective configuration.
#pragma once

#include "types.hpp"

#include <filesystem>
#include <string>
#include <string_view>

namespace cc {

CliOptions parse_cli(int argc, char** argv);
std::string usage();
std::string run_mode_name(RunMode mode);
bool is_perturbation_mode(RunMode mode);
bool is_amide_to_thioether_mode(RunMode mode);
bool is_thioether_to_amide_mode(RunMode mode);
RunSpecification derive_run_spec(const Config& config);
const std::string& target_structure_pdb(const Config& config);
std::string_view target_structure_chain(const Config& config);
Config parse_config_json(const std::string& text);
void apply_cli_overrides(Config& config, const CliOptions& options);
void validate_config(const Config& config);
void resolve_config_paths(Config& config,
                          const std::filesystem::path& config_path,
                          const CliOptions& options);
std::string resolved_config_json(const Config& config);
std::filesystem::path resolve_asset_dir(const std::string& requested);

} // namespace cc
