ft_defaults
fp = uigetdir; 
files = dir(fp);
%%
files = files(~[files.isdir]);
filenames = {files.name};
files = files(contains(filenames, 'elec_mni_frv.mat'));
filenames = {files.name};
%%
subjnames = cellfun(@(fn) fn(1:8), filenames, 'UniformOutput',false);

%% show the electrodes in MNI space on a 3D template brain

figure;
[ftver, ftpath] = ft_version;
template_lh = load([ftpath filesep 'template/anatomy/surface_pial_left.mat']);
template_lh = template_lh.mesh;
template_rh = load([ftpath filesep 'template/anatomy/surface_pial_right.mat']);
template_rh = template_rh.mesh; 

ft_plot_mesh(template_rh, 'facealpha',0.7, 'facecolor',[1,1,1]);
hold on
ft_plot_mesh(template_lh, 'facealpha',0.7, 'facecolor',[1,1,1]);

for fi = 1:length(files)
    f = files(fi); clr = colorwheel(fi/length(files));
    load(fullfile(f.folder, f.name), 'elec_mni_frv');
    ft_plot_sens(elec_mni_frv, 'elecsize',5, 'edgealpha',0, 'facecolor',clr);
end

view([90 90]);
material dull;
lighting gouraud;
camlight;