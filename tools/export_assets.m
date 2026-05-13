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
mkdir(rama_dst); mkdir(mf_dst); mkdir(omega_dst); mkdir(res_dst);

files = dir(fullfile(rama_src, "rama_prepro_*.mat"));
for i = 1:numel(files)
    data = load(fullfile(files(i).folder, files(i).name));
    [~, stem] = fileparts(files(i).name);
    out = fullfile(rama_dst, stem + ".table");
    fid = fopen(out, "w");
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, "CYCLICCHAMP_RAMA_V1\n");
    fprintf(fid, "template %s\n", string(data.template_name));
    if data.is_prepro, situation = "prepro"; else, situation = "normal"; end
    fprintf(fid, "situation %s\n", situation);
    fprintf(fid, "resname %s\n", string(data.resname));
    fprintf(fid, "source_file %s\n", string(data.source_file));
    fprintf(fid, "is_prepro %d\n", logical(data.is_prepro));
    fprintf(fid, "mirror %d\n", logical(data.mirror));
    fprintf(fid, "allowed_energy_cutoff %.17g\n", data.allowed_energy_cutoff);
    fprintf(fid, "cache_version %d\n", data.cache_version);
    fprintf(fid, "n_bins %d\n", data.n_bins);
    fprintf(fid, "step %.17g\n", data.step);
    fprintf(fid, "offset_deg %.17g %.17g\n", data.offset_deg(1), data.offset_deg(2));
    write_vector(fid, "phi_grid", data.phi_grid(:));
    write_vector(fid, "psi_grid", data.psi_grid(:));
    write_vector(fid, "Map", reshape(data.Map.', 1, []));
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

copyfile(fullfile(source_root, "OmegaMap", "*.txt"), omega_dst);
copyfile(fullfile(source_root, "Residue_types", "*.txt"), res_dst);
copyfile(fullfile(source_root, "my_functions", "centroid_*"), mf_dst);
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
