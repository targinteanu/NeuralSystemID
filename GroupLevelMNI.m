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

xyz = nan(63,3,length(files));

for fi = 1:length(files)
    f = files(fi); clr = colorwheel(fi/length(files));
    load(fullfile(f.folder, f.name), 'elec_mni_frv');
    xyzsubj = elec_mni_frv.elecpos;
    xyz(:,:,fi) = xyzsubj;
    xyzsubj = permute(xyzsubj, [1,3,2]);
    xyzsubj = [xyzsubj(1:21,:,:), xyzsubj(22:42,:,:), xyzsubj(43:63,:,:)];
    dv = diff(xyzsubj,[],1); dh = diff(xyzsubj,[],2);
    dv = sqrt(sum(dv.^2,3)); dh = sqrt(sum(dh.^2,3));
    dv = dv(:); dh = dh(:);
    %dv = [dv(:,1); dv(:,2); dv(:,3)]; 
    %dh = [dh(:,1); dh(:,2)]; 
    griddist = [dv; dh];
    disp(subjnames{fi}+": grid dist avg "+mean(griddist)+", std "+std(griddist)+" MNI mm");
    ft_plot_sens(elec_mni_frv, 'elecsize',7, 'edgealpha',1, 'facecolor',clr, 'facealpha',0.5);
end

view([90 90]);
material dull;
lighting gouraud;
camlight;

legend([{'RH','LH'}, subjnames], 'Location','eastoutside')

%% identify contacts shared by subjects 
dtol = 2.9; dnear = 3; % MNI mm
xyzall = reshape(permute(xyz, [1 3 2]), [], 3);
xyzd = permute(xyzall, [1,3,2]);
xyzd = xyzd - permute(xyzd, [2,1,3]);
xyzd = sqrt(sum(xyzd.^2, 3));
for ch = 63:63:size(xyzd,1)
    xyzd((ch-62):ch, (ch-62):ch) = inf;
end
sum(xyzd(:) <= dtol)
figure; histogram(xyzd(:), 'BinLimits',[0,dnear]); grid on;
xlabel('Dist (MNI mm)'); ylabel('# contacts'); 
title("dist between contacts");
subtitle("within "+dnear+" MNI mm"); 
dscore = mat2cell(xyzd,ones(height(xyzd),1));
dscore = cellfun(@(d) mean(d(d <= dnear)), dscore);
[~,drank] = sort(dscore,'ascend');
drank(drank) = 1:length(drank);

cent = xyzall(drank,:); cdist = xyzd(drank, drank);
cent = mat2cell(cent, ones(height(cent),1));
for xi = 1:height(cent)
    if ~isempty(cent{xi})
        for xj = (xi+1):height(cent)
            if cdist(xi,xj) <= dtol
                cent{xi} = [cent{xi}; cent{xj}];
                cent{xj} = [];
            end
        end
    end
end

centN = cellfun(@height, cent); 
cent = cent(centN>0); centN = centN(centN>0);
cent = cellfun(@(p) mean(p,1), cent, 'UniformOutput',false);
cent = cell2mat(cent);
figure; histogram(centN); grid on; 
xlabel('# subjects'); ylabel('# contacts');
title("contacts shared across subjects");
subtitle(dtol+" MNI mm tolerance");

%% {R, L}
cents = {cent(cent(:,1)>=0,:), cent(cent(:,1)<0,:)};
centNs = {centN(cent(:,1)>=0), centN(cent(:,1)<0)};
templatemeshes = {template_rh, template_lh};

%% show counts on template brain
for lat = 1:2 % R, L

    source = struct();
    source.pos = cents{lat};
    source.pow = centNs{lat};
    source.dimord = 'pos';
    source.coordsys = 'mni';
    source.unit = 'mm';

    cfg = [];
    cfg.parameter = 'pow';
    cfg.interpmethod = 'sphere_weighteddistance';
    cfg.sphereradius = dtol;
    interp_source = ft_sourceinterpolate(cfg, source, templatemeshes{lat});

    cfg = [];
    cfg.funparameter = 'pow';
    cfg.funcolorlim = [min(centNs{lat}), max(centNs{lat})]; % normalize
    cfg.method = 'cloud';
    cfg.interpmethod = 'nearest';
    cfg.sphereradius = dtol;
    cfg.camlight = 'no';
    cfg.figure = 'yes';
    %cfg.funcolormap = 'default';

    srcpltcfg = ft_sourceplot(cfg, interp_source, templatemeshes{lat});

    view([0 90]);
    %ax = gca;
    %ax.Children(2).FaceColor = [1,1,1]; % brain mesh
    %ax.Children(2).FaceAlpha = .7; % brain mesh
    %material dull;
    %lighting gouraud;
    camlight;
end

%% anat lbl of common contacts 

atlas = ft_read_atlas('template/atlas/aal/ROI_MNI_V4.nii');

centsel = cent(centN>1,:); centNsel = centN(centN>1);
centR = centsel(:,1)>=0; centL = centsel(:,1)<0;
centssel = {centsel(centR,:), centsel(centL,:)};
centsNsel = {centNsel(centR), centNsel(centL)};

centlbl = cellfun(@(Ns) cell(size(Ns)), centsNsel, 'UniformOutput',false);
centsubj = cellfun(@(c) zeros(size(c,1), length(subjnames)), centssel, ...
    'UniformOutput',false);
for lat = 1:2 % R, L
for ic = 1:size(centssel{lat},1)
    xc = centssel{lat}(ic,:);

    cfg            = [];
    cfg.roi        = xc;
    cfg.atlas      = atlas;
    %cfg.inputcoord = 'mni';
    cfg.output     = 'single';
    labels = ft_volumelookup(cfg, atlas);
    [~, indx] = max(labels.count);
    lbl = labels.name{indx}; lbl(lbl=='_') = ' ';
    centlbl{lat}{ic} = lbl;

    dc = xyz - xc; dc = sqrt(sum(dc.^2,2));
    for is = 1:length(subjnames)
        centsubj{lat}(ic,is) = sum(dc(:,:,is)<=dtol);
    end
end
end
%% show heatmaps to find subj groups 
figure;
for lat = 1:2 % R, L
    centsubjl = centsubj{lat};
    inclsubj = sum(centsubjl,1) > 0;
    inclcent = sum(centsubjl,2) > 0;
    centsubjl = centsubjl(inclcent, inclsubj);
    centlbll = centlbl{lat}(inclcent);
    centlbll = (1:length(centlbll))' + ": " + string(centlbll);
    subplot(1,2,lat);
    heatmap(subjnames(inclsubj), centlbll, centsubjl);
    set(gca(), 'FontSize',8);
    xlabel('Subject'); 
    ylabel('contact'); 
end

%% assign subj groups 
subjgrp = {{...
    {'PD23N007', 'PD24N007', 'PD26N002'},   ... R parietal
    {'PD23N003', 'PD23N009', 'PD26N006'}},{ ... R peri-central
    {'PD25N009', 'PD25N010', 'PD25N013'},   ... L prefrontal
    {'PD22N008', 'PD24N001', 'PD26N007'}}}; ... L peri-central
subjgrpxyz = cellfun(@(c) cell(size(c)), subjgrp, 'UniformOutput',false);
subjgrplbl = subjgrpxyz;

for lat = 1:length(subjgrp)
    centsubjl = centsubj{lat};
    for sg = 1:length(subjgrp{lat})
        sn = subjgrp{lat}{sg};
        inclsubj = cellfun(@(name) find(strcmp(name, subjnames)), sn);
        centsubjlg = centsubjl(:,inclsubj);
        inclcent = prod(centsubjlg,2) > 0;
        subjgrpxyz{lat}{sg} = centssel{lat}(inclcent,:);
        centlbll = centlbl{lat}(inclcent);
        centlbll = unique(centlbll);
        if length(centlbll) > 1
            centlbll = centlbll(~strcmp(centlbll, 'no label found'));
            if length(centlbll) > 1
                centlbll = join(centlbll, ' & ');
            end
        end
        subjgrplbl{lat}(sg) = centlbll;
    end
end

%% show subj grp elecs
figure;
ft_plot_mesh(template_rh, 'facealpha',0.7, 'facecolor',[1,1,1]);
hold on
ft_plot_mesh(template_lh, 'facealpha',0.7, 'facecolor',[1,1,1]);
lgd = ["RH", "LH"];
for lat = 1:length(subjgrp)
    for sg = 1:length(subjgrp{lat})
        xyzg = subjgrpxyz{lat}{sg};
        plot3(xyzg(:,1), xyzg(:,2), xyzg(:,3), 'o', ...
            'MarkerSize',4, 'LineWidth',3);
        lgd = [lgd, string(subjgrplbl{lat}{sg})];
    end
end
legend(lgd, 'Location','eastoutside')
view([90 90]);
material dull;
lighting gouraud;
camlight;