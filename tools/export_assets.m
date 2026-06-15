function export_assets(source_root, dest_root)
%EXPORT_ASSETS Convert MATLAB cache files into C++ runtime text assets.

if nargin < 1 || isempty(source_root)
    source_root = fileparts(fileparts(mfilename('fullpath')));
end
if nargin < 2 || isempty(dest_root)
    dest_root = fullfile(pwd, "assets", "v1");
end

rama_src = fullfile(source_root, "RamaMap");
rama_dst = fullfile(dest_root, "RamaMap");
mf_dst = fullfile(dest_root, "my_functions");
omega_dst = fullfile(dest_root, "OmegaMap");
res_dst = fullfile(dest_root, "Residue_types");
addpath(fullfile(source_root, "my_functions"));
mkdir(rama_dst); mkdir(mf_dst); mkdir(omega_dst); mkdir(res_dst);

files = dir(fullfile(rama_src, "rama_prepro_*.mat"));
required_rama_fields = {'template_name', 'resname', 'source_file', 'is_prepro', ...
    'mirror', 'allowed_energy_cutoff', 'n_bins', 'step', 'offset_deg', ...
    'phi_grid', 'psi_grid', 'raw_score', 'Map', 'A'};
for i = 1:numel(files)
    data = load(fullfile(files(i).folder, files(i).name));
    missing = required_rama_fields(~isfield(data, required_rama_fields));
    if ~isempty(missing)
        error("Rama cache %s is missing required metadata: %s", ...
            files(i).name, strjoin(string(missing), ", "));
    end
    [~, stem] = fileparts(files(i).name);
    [expected_template, expected_situation] = parse_rama_cache_stem(stem);
    template = string(data.template_name);
    is_prepro = logical(data.is_prepro);
    if is_prepro, situation = "prepro"; else, situation = "normal"; end
    if template ~= expected_template || situation ~= expected_situation
        error("Rama cache metadata does not match filename %s: template=%s, situation=%s", ...
            files(i).name, template, situation);
    end
    resname = string(data.resname);
    source_file = string(data.source_file);
    mirror = logical(data.mirror);
    allowed_energy_cutoff = rama_export_cutoff(template);
    Map = rama_prepro("allowed_map", data.raw_score, allowed_energy_cutoff);
    out = fullfile(rama_dst, stem + ".table");
    fid = fopen(out, "w");
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, "CYCLICCHAMP_RAMA_V1\n");
    fprintf(fid, "template %s\n", template);
    fprintf(fid, "situation %s\n", situation);
    fprintf(fid, "resname %s\n", resname);
    fprintf(fid, "source_file %s\n", source_file);
    fprintf(fid, "is_prepro %d\n", is_prepro);
    fprintf(fid, "mirror %d\n", mirror);
    fprintf(fid, "allowed_energy_cutoff %.17g\n", allowed_energy_cutoff);
    fprintf(fid, "n_bins %d\n", data.n_bins);
    fprintf(fid, "step %.17g\n", data.step);
    fprintf(fid, "offset_deg %.17g %.17g\n", data.offset_deg(1), data.offset_deg(2));
    write_vector(fid, "phi_grid", data.phi_grid(:));
    write_vector(fid, "psi_grid", data.psi_grid(:));
    write_vector(fid, "raw_score", reshape(data.raw_score.', 1, []));
    write_vector(fid, "Map", reshape(Map.', 1, []));
    write_vector(fid, "A", reshape(permute(data.A, [3 2 1]), 1, []));
    fprintf(fid, "END\n");
end

pot = load(fullfile(source_root, "my_functions", "thioether_dihedral_potential.mat"));
fid = fopen(fullfile(mf_dst, "thioether_dihedral_potential.table"), "w");
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, "CYCLICCHAMP_THIOETHER_V1\n");
fprintf(fid, "y_mean %.17g\n", pot.y_mean);
fprintf(fid, "K12 %d\n", pot.K12);
fprintf(fid, "K23 %d\n", pot.K23);
fprintf(fid, "beta %d\n", numel(pot.beta));
write_plain_numbers(fid, pot.beta(:));
fprintf(fid, "END\n");
clear cleanup;


write_disulfide_splines(source_root, mf_dst);

copyfile(fullfile(source_root, "OmegaMap", "*.txt"), omega_dst);
copyfile(fullfile(source_root, "Residue_types", "*.txt"), res_dst);
copyfile(fullfile(source_root, "my_functions", "centroid_*"), mf_dst);
end

function cutoff = rama_export_cutoff(template)
template = upper(string(template));
if template == "NALA" || template == "DNALA"
    cutoff = 6;
else
    cutoff = 12;
end
end

function write_vector(fid, label, values)
fprintf(fid, "%s\n", label);
write_plain_numbers(fid, values);
end

function write_plain_numbers(fid, values)
for i = 1:numel(values)
    fprintf(fid, "%.17g", values(i));
    if mod(i, 8) == 0 || i == numel(values)
        fprintf(fid, "\n");
    else
        fprintf(fid, " ");
    end
end
end

function [template, situation] = parse_rama_cache_stem(stem)
name = erase(string(stem), "rama_prepro_");
parts = split(name, "_");
situation = parts(end);
template = strjoin(parts(1:end-1), "_");
end

function write_disulfide_splines(source_root, mf_dst)
fid = fopen(fullfile(mf_dst, "disulfide_splines.table"), "w");
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, "CYCLICCHAMP_DISULFIDE_SPLINES_V1\n");
write_disulfide_spline(fid, "CaCbCb", fullfile(source_root, "my_functions", "centroid_CaCbCb_angle_score"), true);
write_disulfide_spline(fid, "CaCbCbCa", fullfile(source_root, "my_functions", "centroid_CaCbCbCa_dihedral_score"), false);
write_disulfide_spline(fid, "NCaCaC", fullfile(source_root, "my_functions", "centroid_backbone_dihedral_score"), false);
fprintf(fid, "END\n");
end

function write_disulfide_spline(fid, label, hist_file, prepend)
[min_val, max_val, step_size, values] = read_histogram_asset(hist_file);
x = min_val:step_size:max_val;
y = values;
if prepend
    x = [0, x];
    y = [100; y(:)];
end
pp = spline(x, y);
[breaks, coeffs] = unmkpp(pp);
fprintf(fid, "spline %s %d\n", label, numel(breaks));
fprintf(fid, "breaks\n");
write_plain_numbers(fid, breaks(:));
fprintf(fid, "coefficients\n");
write_plain_numbers(fid, reshape(coeffs.', [], 1));
end

function [min_val, max_val, step_size, data_values] = read_histogram_asset(hist_file)
fid = fopen(hist_file, "rt");
if fid == -1
    error("Could not open histogram file: %s", hist_file);
end
cleanup = onCleanup(@() fclose(fid));
min_val = NaN;
max_val = NaN;
step_size = NaN;
data_values = [];
while ~feof(fid)
    line = fgetl(fid);
    if contains(line, '@minimum')
        min_val = sscanf(line, '@minimum %f');
    elseif contains(line, '@maximum')
        max_val = sscanf(line, '@maximum %f');
    elseif contains(line, '@step')
        step_size = sscanf(line, '@step %f');
    elseif ~startsWith(line, '#') && ~startsWith(line, '@') && ~isempty(line)
        data_values = [data_values; sscanf(line, '%f')]; %#ok<AGROW>
    end
end
expected_bins = round((max_val - min_val) / step_size);
if numel(data_values) ~= expected_bins
    error("Histogram bin number is incorrect in %s", hist_file);
end
data_values = [data_values; data_values(end)];
end
