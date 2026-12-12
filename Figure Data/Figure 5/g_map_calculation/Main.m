%% ============================================================
%  GRAPPA g-factor comparison for two hardware configurations
%  - Uses Siemens TWIX .dat via mapVBVD
%  - Uses external noise-only scans for coil noise covariance
%  - Prewhitens data (no manual per-channel scaling)
%  - Computes pseudo-multiple-replica g-factor maps
%  - Displays central slices and interactive ROI stats
%
%  Requirements:
%    1) mapVBVD on MATLAB path
%    2) grappa() on MATLAB path from https://github.com/mchiew/grappa-tutorial
%
%  Notes:
%    - This script assumes 2D GRE data with 4 receive channels.
%    - It assumes the accelerated scan contains .image and .refscan.
%    - It assumes grappa(us_kspace, acs_kspace, R, kernel) returns
%      reconstructed full k-space in [nCha Nx Ny].
%    - For pseudo replicas, GRAPPA weights should ideally be fixed.
%      If your grappa() function internally refits weights each time,
%      this script still runs, but a separated fit/apply GRAPPA is better.
%% ============================================================

clear; clc; %close all;

%% ---------------- User settings ----------------
baseDir = ''; % filepath

% Hardware pair A: "Ref"
pairA.nonacc = fullfile(baseDir, 'meas_MID00029_FID27310_gre_Ref.dat');
pairA.acc    = fullfile(baseDir, 'meas_MID00030_FID27311_gre_Ref_Acc.dat');
pairA.noise  = fullfile(baseDir, 'meas_MID00653_FID24845_GRE_ref_2nd_EDFA12G_NoiseScan.dat');
pairA.label  = 'Hardware A: Ref';

% Hardware pair B: "Opt_EDFA12"
pairB.nonacc = fullfile(baseDir, 'meas_MID00062_FID27343_gre_Opt_EDFA_12_NonAcc.dat');
pairB.acc    = fullfile(baseDir, 'meas_MID00063_FID27344_gre_Opt_EDFA_12_Acc2.dat');
pairB.noise  = fullfile(baseDir, 'meas_MID00652_FID24844_GRE_Optic_2nd_EDFA12G_NoiseScan.dat');
pairB.label  = 'Hardware B: Opt_EDFA12';

% Reconstruction / PMR settings
opts.R = [1 2];                 % 2-fold phase-encode acceleration
opts.kernel = [3 4];            % GRAPPA kernel
opts.nRep = 2000;                % pseudo replicas
opts.doRemoveOS = true;
opts.displayClimMode = 'auto';  % 'auto' or 'manual'
opts.displayClim = [];          % e.g. [0 1.8e-6] if manual
opts.gClim = [1 2];
opts.maskFrac = 0.05;           % mask threshold relative to max mean nonacc
opts.sliceMode = 'central';     % for multislice data
opts.rotate180 = true;          % keep similar display orientation as your script
opts.channelOrder = [2 1 4 3];  % reorder if needed; set [] to disable
opts.useChannelScaling = true;          % enable / disable scaling experiment
opts.scaleMode = 'median_mask';         % 'manual' or 'median_mask'
% opts.manualScaleVec = [1 1 1 1];        % used if scaleMode = 'manual'
opts.scaleApplyTo = 'Hardware B: Opt_EDFA12';   % label match
opts.scaleMaskFrac = 0.15;              % phantom mask threshold for scale estimation
opts.useChannelScaling = true;
opts.scaleMode = 'manual';
opts.manualScaleVec = [1 30 5 20 ].^-1;

%%
fprintf('\nNoise file A:\n%s\n', pairA.noise);
fprintf('Noise file B:\n%s\n', pairB.noise);

dA = dir(pairA.noise);
dB = dir(pairB.noise);

fprintf('A bytes = %d, date = %s\n', dA.bytes, dA.date);
fprintf('B bytes = %d, date = %s\n', dB.bytes, dB.date);

%% ---------------- Run both pairs ----------------
resA = process_pair(pairA, opts);
resB = process_pair(pairB, opts);

Psi_A = resA.Psi;        % 4x4 noise covariance for Hardware A
Psi_B = resB.Psi;        % 4x4 noise covariance for Hardware B

disp(Psi_A)
disp(Psi_B)

save('noise_covariances.mat','Psi_A','Psi_B');
fprintf('\nMax abs difference Psi_A - Psi_B = %.12g\n', max(abs(Psi_A(:) - Psi_B(:))));

%%
sigma_A = sqrt(real(diag(Psi_A)));
sigma_B = sqrt(real(diag(Psi_B)));

Corr_A = Psi_A ./ (sigma_A * sigma_A.');
Corr_B = Psi_B ./ (sigma_B * sigma_B.');

% disp('Hardware A: noise std per channel:');
% disp(sigma_A.');
% 
% disp('Hardware B: noise std per channel:');
% disp(sigma_B.');
% 
% disp('Hardware A: noise correlation matrix:');
% disp(Corr_A);
% 
% disp('Hardware B: noise correlation matrix:');
% disp(Corr_B);
plot_noise_corr_db(Corr_A, '4-Channel Hardware A', 'c');
plot_noise_corr_db(Corr_B, '4-Channel Hardware B', 'd');

%% ---------------- Display central slices ----------------
figure('Name','Central slices','Color','w');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

nexttile;
imagesc(resA.nonacc_show);
axis image off; colormap gray;
title([pairA.label ' | NonAcc']);
apply_display_clim(resA.nonacc_show, opts);

nexttile;
imagesc(resA.acc_show);
axis image off; colormap gray;
title([pairA.label ' | Acc']);
apply_display_clim(resA.acc_show, opts);

nexttile;
imagesc(resB.nonacc_show);
axis image off; colormap gray;
title([pairB.label ' | NonAcc']);
apply_display_clim(resB.nonacc_show, opts);

nexttile;
imagesc(resB.acc_show);
axis image off; colormap gray;
title([pairB.label ' | Acc']);
apply_display_clim(resB.acc_show, opts);

%% ---------------- Display g-factor maps ----------------
figure('Name','g-factor maps','Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile;
imagesc(resA.gmap_show);
axis image off; colormap parula; colorbar;
clim(opts.gClim);
title([pairA.label ' | g-factor']);

nexttile;
imagesc(resB.gmap_show);
axis image off; colormap parula; colorbar;
clim(opts.gClim);
title([pairB.label ' | g-factor']);

%% ---------------- Interactive ROI on each g-map ----------------
fprintf('\n================ ROI analysis ================\n');

% Draw ROI once on first g-map
[gA_mean, gA_std, roiPos] = interactive_roi_stats_draw(resA.gmap_show, opts.gClim, ...
    [pairA.label ' | draw ROI on g-map']);
fprintf('%s ROI g-factor = %.4f +/- %.4f\n', pairA.label, gA_mean, gA_std);

% Apply identical ROI to second g-map automatically
[gB_mean, gB_std] = interactive_roi_stats_apply(resB.gmap_show, opts.gClim, ...
    [pairB.label ' | same ROI copied from first g-map'], roiPos);
fprintf('%s ROI g-factor = %.4f +/- %.4f\n', pairB.label, gB_mean, gB_std);

% Optional: use same ROI coordinates on both maps
sameROI = false;
if sameROI
    [gA2_mean, gA2_std] = roi_stats_from_position(resA.gmap_show, roiA_pos);
    [gB2_mean, gB2_std] = roi_stats_from_position(resB.gmap_show, roiA_pos);
    fprintf('\nSame-ROI comparison using ROI from %s:\n', pairA.label);
    fprintf('%s ROI g-factor = %.4f +/- %.4f\n', pairA.label, gA2_mean, gA2_std);
    fprintf('%s ROI g-factor = %.4f +/- %.4f\n', pairB.label, gB2_mean, gB2_std);
end

%% ---------------- Summary in command window ----------------
fprintf('\n================ Summary ================\n');
fprintf('%s: ROI g = %.4f +/- %.4f\n', pairA.label, gA_mean, gA_std);
fprintf('%s: ROI g = %.4f +/- %.4f\n', pairB.label, gB_mean, gB_std);
disp('Hardware A scaleVec:');
disp(resA.scaleVec);

disp('Hardware B scaleVec:');
disp(resB.scaleVec);

%% ============================================================
%                        FUNCTIONS
%% ============================================================
function plot_noise_corr_db(Corr, arrayTitle, panelLetter)
    % Convert magnitude correlation to dB
    CorrAbs = abs(Corr);
    CorrdB = 20 * log10(max(CorrAbs, 1e-12));

    % Force diagonal to 0 dB
    nCha = size(CorrdB, 1);
    CorrdB(1:nCha+1:end) = 0;

    % Keep lower triangle incl. diagonal, hide upper triangle
    maskUpper = triu(true(nCha), 1);
    CorrShow = CorrdB;
    CorrShow(maskUpper) = NaN;

    figure('Color','w');
    imagesc(CorrShow, [-40 0]);
    axis image;
    set(gca, 'XTick', 1:nCha, 'YTick', 1:nCha, ...
             'XAxisLocation', 'bottom', ...
             'YDir', 'normal', ...
             'FontSize', 10);
    xlabel('Readout Channel');
    ylabel('Input Channel');
    title({sprintf('%s', arrayTitle), 'Noise correlation (dB)'}, 'FontWeight', 'bold');

    % White background for hidden upper triangle
    colormap(parula(256));
    set(gca, 'Color', [1 1 1]);

    colorbar;
    c = colorbar;
    c.Label.String = 'dB';

    hold on;

    % Draw cell borders
    for k = 0.5:1:(nCha+0.5)
        plot([0.5, nCha+0.5], [k, k], 'k-', 'LineWidth', 0.5);
        plot([k, k], [0.5, nCha+0.5], 'k-', 'LineWidth', 0.5);
    end

    % Overlay numbers
    for i = 1:nCha
        for j = 1:nCha
            if j <= i
                val = CorrShow(i,j);

                if isnan(val)
                    continue;
                end

                % Choose text color for readability
                if val < -20
                    txtColor = 'w';
                else
                    txtColor = 'k';
                end

                text(j, i, sprintf('%.2f', val), ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle', ...
                    'FontSize', 9, ...
                    'FontWeight', 'bold', ...
                    'Color', txtColor);
            end
        end
    end

    % Optional panel letter
    if nargin >= 3 && ~isempty(panelLetter)
        annotation('textbox', [0.02 0.92 0.05 0.05], ...
            'String', panelLetter, ...
            'LineStyle', 'none', ...
            'FontWeight', 'bold', ...
            'FontSize', 12);
    end
end
function res = process_pair(pair, opts)

    fprintf('\n----------------------------------------\n');
    fprintf('Processing %s\n', pair.label);
    fprintf('----------------------------------------\n');

    % 1) Noise covariance from noise-only scan
    Psi = estimate_noise_covariance(pair.noise, opts);
    fprintf('Noise covariance estimated from: %s\n', pair.noise);

    % 2) Read nonaccelerated image k-space
    k_non = read_twix_image(pair.nonacc, opts);
    % expected shape after helper: [Nx Ny nCha nSl]
    [Nx, Ny, nCha, nSl] = size4d(k_non);
    fprintf('NonAcc size: Nx=%d Ny=%d nCha=%d nSl=%d\n', Nx, Ny, nCha, nSl);

    % 3) Read accelerated image and ACS/reference k-space
    [k_acc_img, k_acc_ref] = read_twix_acc(pair.acc, opts);
    [nCha2, Nx2, Ny_acq, nSl2] = size4d_chanfirst(k_acc_img);
    [nCha3, Nx3, Ny_ref, nSl3] = size4d_chanfirst(k_acc_ref);
    fprintf('Acc image size: nCha=%d Nx=%d Ny=%d nSl=%d\n', nCha2, Nx2, Ny_acq, nSl2);
    fprintf('Acc ref   size: nCha=%d Nx=%d Ny=%d nSl=%d\n', nCha3, Nx3, Ny_ref, nSl3);

    if Nx ~= Nx2
        error('Nx mismatch between nonacc and acc data.');
    end
    if nCha ~= nCha2 || nCha ~= nCha3
        error('Channel count mismatch across data/noise.');
    end
    if nSl ~= nSl2
        error('Slice count mismatch between nonacc and acc image.');
    end

    Ny_full = Ny;

    % 4) Prewhiten all data
    k_non_w     = prewhiten_kspace_dim3(k_non, Psi);       % [Nx Ny nCha nSl]
    k_acc_img_w = prewhiten_kspace_dim1(k_acc_img, Psi);   % [nCha Nx Ny_acq nSl]
    k_acc_ref_w = prewhiten_kspace_dim1(k_acc_ref, Psi);   % [nCha Nx Ny_ref nSl]


    scaleVec = ones(1, nCha);

if opts.useChannelScaling && contains(pair.label, opts.scaleApplyTo, 'IgnoreCase', true)

    switch lower(opts.scaleMode)

        case 'manual'
            scaleVec = opts.manualScaleVec(:).';
            if numel(scaleVec) ~= nCha
                error('manualScaleVec must have one value per channel.');
            end

        case 'median_mask'
                % Build temporary nonacc coil images from whitened data
                img_non_tmp = ifft2c_dim3(k_non_w);      % [Nx Ny nCha nSl]
                sl_tmp = pick_slice(size(img_non_tmp,4), opts.sliceMode);
                img_non_tmp_abs = abs(img_non_tmp(:,:,:,sl_tmp));

                % RSS mask
                rss_tmp = sqrt(sum(img_non_tmp_abs.^2, 3));
                mask_tmp = rss_tmp > opts.scaleMaskFrac * max(rss_tmp(:));

                chan_stat = zeros(1, nCha);
                for c = 1:nCha
                    vals = img_non_tmp_abs(:,:,c);
                    vals = vals(mask_tmp);
                    chan_stat(c) = median(vals);
                end

                target = mean(chan_stat);
                scaleVec = target ./ chan_stat;

            otherwise
                error('Unknown scaleMode: %s', opts.scaleMode);
    end

    fprintf('Applying channel scaling to %s\n', pair.label);
    fprintf('scaleVec = %s\n', mat2str(scaleVec,4));
end


        % Apply scaleVec to whitened k-space
    k_non_w     = apply_channel_scale_dim3(k_non_w, scaleVec);     % [Nx Ny nCha nSl]
    k_acc_img_w = apply_channel_scale_dim1(k_acc_img_w, scaleVec); % [nCha Nx Ny nSl]
    k_acc_ref_w = apply_channel_scale_dim1(k_acc_ref_w, scaleVec); % [nCha Nx Ny nSl]



    % 5) Zero-fill accelerated acquired k-space into full Ny
    k_acc_img_w_zf = zeros(nCha, Nx, Ny_full, nSl, 'like', k_acc_img_w);
    start_idx = floor((Ny_full - Ny_acq)/2) + 1;
    end_idx   = start_idx + Ny_acq - 1;
    k_acc_img_w_zf(:,:,start_idx:end_idx,:) = k_acc_img_w;
    fprintf('Zero-fill Acc image lines into full Ny = %d, range = %d:%d\n', ...
        Ny_full, start_idx, end_idx);

    % 6) Reconstruct original nonacc and acc images
    img_non_w = ifft2c_dim3(k_non_w);                      % [Nx Ny nCha nSl]

    

    % If your grappa function works slice-by-slice only, loop explicitly
    k_acc_full_w = zeros(nCha, Nx, Ny_full, nSl, 'like', k_acc_img_w_zf);
    for s = 1:nSl
        k_acc_full_w(:,:,:,s) = grappa( ...
            k_acc_img_w_zf(:,:,:,s), ...
            k_acc_ref_w(:,:,:,min(s,size(k_acc_ref_w,4))), ...
            opts.R, opts.kernel);
    end

    img_acc_w = ifft2c_dim1_to_dim3(k_acc_full_w);         % [Nx Ny nCha nSl]

    % 7) Optional channel reorder for display consistency
    if ~isempty(opts.channelOrder) && numel(opts.channelOrder) == nCha
        img_non_w = img_non_w(:,:,opts.channelOrder,:);
        img_acc_w = img_acc_w(:,:,opts.channelOrder,:);
        k_non_w = k_non_w(:,:,opts.channelOrder,:);
    end

    % 8) Coil combine in whitened domain (RSS)
    img_non_comb = rss_combine(abs(img_non_w));            % [Nx Ny nSl]
    img_acc_comb = rss_combine(abs(img_acc_w));            % [Nx Ny nSl]

    % 9) Pseudo multiple replicas
    R_eff = prod(opts.R);
    rep_non = zeros(Nx, Ny, nSl, opts.nRep, 'single');
    rep_acc = zeros(Nx, Ny, nSl, opts.nRep, 'single');

    fprintf('Running pseudo replicas: nRep = %d\n', opts.nRep);
    for r = 1:opts.nRep
        if mod(r,20) == 0 || r == 1 || r == opts.nRep
            fprintf('  replica %d / %d\n', r, opts.nRep);
        end

        % NonAcc replica: add white complex noise in whitened domain
        k_non_rep = add_white_noise_dim3(k_non_w);
        img_non_rep = ifft2c_dim3(k_non_rep);
        if ~isempty(opts.channelOrder) && numel(opts.channelOrder) == nCha
            img_non_rep = img_non_rep(:,:,opts.channelOrder,:);
        end
        rep_non(:,:,:,r) = single(rss_combine(abs(img_non_rep)));

        % Acc replica: add white noise to accelerated image and ACS
        % Note: ideally GRAPPA weights are fit once on original ACS and reused.
        k_acc_img_rep = add_white_noise_dim1(k_acc_img_w);
        k_acc_ref_rep = add_white_noise_dim1(k_acc_ref_w);

        k_acc_img_rep_zf = zeros(nCha, Nx, Ny_full, nSl, 'like', k_acc_img_rep);
        k_acc_img_rep_zf(:,:,start_idx:end_idx,:) = k_acc_img_rep;

        k_acc_full_rep = zeros(nCha, Nx, Ny_full, nSl, 'like', k_acc_img_rep_zf);
        for s = 1:nSl
            k_acc_full_rep(:,:,:,s) = grappa( ...
                k_acc_img_rep_zf(:,:,:,s), ...
                k_acc_ref_rep(:,:,:,min(s,size(k_acc_ref_rep,4))), ...
                opts.R, opts.kernel);
        end

        img_acc_rep = ifft2c_dim1_to_dim3(k_acc_full_rep);
        if ~isempty(opts.channelOrder) && numel(opts.channelOrder) == nCha
            img_acc_rep = img_acc_rep(:,:,opts.channelOrder,:);
        end
        rep_acc(:,:,:,r) = single(rss_combine(abs(img_acc_rep)));
    end

    % 10) Replica statistics
    mean_non = mean(rep_non, 4);
    std_non  = std(rep_non, 0, 4);

    mean_acc = mean(rep_acc, 4);
    std_acc  = std(rep_acc, 0, 4);

    SNR_non = mean_non ./ max(std_non, eps);
    SNR_acc = mean_acc ./ max(std_acc, eps);

    gmap = SNR_non ./ max(SNR_acc * sqrt(R_eff), eps);

    % 11) Masking based on nonacc mean image
    norm_ref = mean_non ./ max(mean_non(:));
    mask = norm_ref > opts.maskFrac;
    gmap(~mask) = NaN;

    % 12) Central slice extraction
    sl = pick_slice(size(gmap,3), opts.sliceMode);

    nonacc_show = img_non_comb(:,:,sl);
    acc_show    = img_acc_comb(:,:,sl);
    gmap_show   = gmap(:,:,sl);

    if opts.rotate180
        nonacc_show = rot90(nonacc_show, 2);
        acc_show    = rot90(acc_show, 2);
        gmap_show   = rot90(gmap_show, 2);
    end

    % Save outputs
    res.Psi = Psi;
    res.img_non_comb = img_non_comb;
    res.img_acc_comb = img_acc_comb;
    res.gmap = gmap;
    res.nonacc_show = nonacc_show;
    res.acc_show = acc_show;
    res.gmap_show = gmap_show;
    res.slice = sl;
    res.start_idx = start_idx;
    res.end_idx = end_idx;
    res.Ny_full = Ny_full;
    res.label = pair.label;

    res.scaleVec = scaleVec;

end

% function Psi = estimate_noise_covariance(noiseFile, opts)
%     twix = mapVBVD(noiseFile);
% 
%     if iscell(twix)
%         raids = twix;
%     else
%         raids = {twix};
%     end
% 
%     fprintf('Inspecting noise TWIX raids for file:\n  %s\n', noiseFile);
% 
%     chosenObj = [];
%     chosenField = '';
% 
%     for ir = 1:numel(raids)
%         r = raids{ir};
%         fn = fieldnames(r);
%         fprintf('  Raid %d fields: %s\n', ir, strjoin(fn(:).', ', '));
% 
%         candidateFields = {'noise','image','phasecor','refscan'};
%         for k = 1:numel(candidateFields)
%             f = candidateFields{k};
%             if isfield(r, f)
%                 try
%                     obj = r.(f);
% 
%                     if opts.doRemoveOS
%                         try
%                             obj.flagRemoveOS = 1;
%                         catch
%                         end
%                     end
% 
%                     tmp = obj();
%                     if ~isempty(tmp)
%                         chosenObj = obj;
%                         chosenField = sprintf('raid %d -> .%s', ir, f);
%                         break;
%                     end
%                 catch ME
%                     fprintf('    Could not read .%s in raid %d: %s\n', f, ir, ME.message);
%                 end
%             end
%         end
% 
%         if ~isempty(chosenObj)
%             break;
%         end
%     end
% 
%     if isempty(chosenObj)
%         error(['Could not find readable noise-like data in TWIX file. ' ...
%                'Check printed raid fields and choose the correct object manually.']);
%     end
% 
%     fprintf('  Using %s for noise covariance.\n', chosenField);
% 
%     noise_raw = chosenObj();
%     noise_raw = squeeze(noise_raw);
%     s = size(noise_raw);
% 
%     fprintf('  Raw noise data size: %s\n', mat2str(s));
% 
%     % Expected common case here:
%     % noise_raw size = [256 4 128 2]
%     % Interpret as [samples, channels, something, something]
%     % We want N = [nCha x nSamplesTotal]
%     if numel(s) >= 2 && s(2) <= 128 && s(2) > 1
%         noise_perm = permute(noise_raw, [2 1 3 4 5 6 7 8]);
%         nCha = size(noise_perm, 1);
%         N = reshape(noise_perm, nCha, []);
%     else
%         % fallback: smallest non-singleton dimension = channel dim
%         dims = find(s > 1);
%         [~, idx] = min(s(dims));
%         chDim = dims(idx);
%         permOrder = [chDim, setdiff(1:max(ndims(noise_raw), numel(s)), chDim, 'stable')];
%         noise_perm = permute(noise_raw, permOrder);
%         nCha = size(noise_perm, 1);
%         N = reshape(noise_perm, nCha, []);
%     end
% 
%     % Remove DC offset
%     N = N - mean(N, 2);
% 
%     % Simple fingerprints
%     fp1 = sum(abs(N(:,1:min(1000,size(N,2)))).^2, 'all');
%     fp2 = sum(real(N(:,1:min(1000,size(N,2)))), 'all');
%     fp3 = sum(imag(N(:,1:min(1000,size(N,2)))), 'all');
% 
%     % Covariance
%     Psi = (N * N') / max(size(N,2) - 1, 1);
%     Psi = (Psi + Psi') / 2;
% 
%     fprintf('  Noise matrix reshaped to [nCha x nSamples] = [%d x %d]\n', size(N,1), size(N,2));
%     fprintf('  diag(Psi) = %s\n', mat2str(real(diag(Psi)).', 4));
%     fprintf('  fingerprint energy = %.12g\n', fp1);
%     fprintf('  fingerprint real-sum = %.12g\n', fp2);
%     fprintf('  fingerprint imag-sum = %.12g\n', fp3);
% end
function Psi = estimate_noise_covariance(noiseFile, opts)
    twix = mapVBVD(noiseFile);

    if ~iscell(twix) || numel(twix) < 2
        error('Expected a VD multi-raid TWIX file with at least 2 raids: %s', noiseFile);
    end

    % Per your student's note: use raid 2 image data
    t = twix{2};

    if ~isfield(t, 'image')
        error('Raid 2 does not contain .image in file: %s', noiseFile);
    end

    if opts.doRemoveOS
        t.image.flagRemoveOS = 1;
    end

    noise_raw = t.image();
    noise_raw = squeeze(noise_raw);

    fprintf('Using twix{2}.image() for noise covariance: %s\n', noiseFile);
    fprintf('  Raw image-based noise data size: %s\n', mat2str(size(noise_raw)));

    s = size(noise_raw);

    % Common case from your files:
    % [samples, channels, lines, averages] or similar
    if numel(s) >= 2 && s(2) <= 128 && s(2) > 1
        noise_perm = permute(noise_raw, [2 1 3 4 5 6 7 8]);
        nCha = size(noise_perm, 1);
        N = reshape(noise_perm, nCha, []);
    else
        dims = find(s > 1);
        [~, idx] = min(s(dims));
        chDim = dims(idx);
        permOrder = [chDim, setdiff(1:max(ndims(noise_raw), numel(s)), chDim, 'stable')];
        noise_perm = permute(noise_raw, permOrder);
        nCha = size(noise_perm, 1);
        N = reshape(noise_perm, nCha, []);
    end

    % Remove per-channel DC
    N = N - mean(N, 2);

    % Covariance
    Psi = (N * N') / max(size(N,2) - 1, 1);
    Psi = (Psi + Psi') / 2;

    % Diagnostics
    sigma = sqrt(real(diag(Psi)));
    Corr  = Psi ./ (sigma * sigma.');

    fp1 = sum(abs(N(:,1:min(1000,size(N,2)))).^2, 'all');
    fp2 = sum(real(N(:,1:min(1000,size(N,2)))), 'all');
    fp3 = sum(imag(N(:,1:min(1000,size(N,2)))), 'all');

    fprintf('  Noise matrix reshaped to [nCha x nSamples] = [%d x %d]\n', size(N,1), size(N,2));
    fprintf('  diag(Psi) = %s\n', mat2str(real(diag(Psi)).', 4));
    fprintf('  fingerprint energy   = %.12g\n', fp1);
    fprintf('  fingerprint real-sum = %.12g\n', fp2);
    fprintf('  fingerprint imag-sum = %.12g\n', fp3);
    fprintf('  max |Corr offdiag|   = %.4f\n', max(abs(Corr(~eye(size(Corr,1))))));
end
function k = read_twix_image(fileName, opts)
    twix = mapVBVD(fileName);

    if iscell(twix)
        raids = twix;
    else
        raids = {twix};
    end

    chosen = [];
    chosenRaid = NaN;

    for ir = 1:numel(raids)
        r = raids{ir};
        if isfield(r, 'image')
            try
                obj = r.image;
                if opts.doRemoveOS
                    obj.flagRemoveOS = 1;
                end
                tmp = obj();
                if ~isempty(tmp)
                    chosen = obj;
                    chosenRaid = ir;
                    break;
                end
            catch
            end
        end
    end

    if isempty(chosen)
        error('Could not find readable .image object in %s', fileName);
    end

    fprintf('  read_twix_image: using raid %d\n', chosenRaid);

    raw = chosen();
    raw = permute(raw, [1,3,2,8,4,5,6,7]);
    raw = squeeze(raw);
    k = ensure_dim3_channels(raw);
end
function [m, s, pos] = interactive_roi_stats_draw(img, gClim, figTitle)
    figure('Name', figTitle, 'Color', 'w');
    imagesc(img);
    axis image off;
    colormap parula;
    colorbar;
    clim(gClim);
    title(figTitle);

    h = drawrectangle('Color','r','LineWidth',1.5);

    wait(h);
    pos = round(h.Position);   % [x y w h]

    [m, s] = roi_stats_from_position(img, pos);

    hold on;
    rectangle('Position', pos, 'EdgeColor','r', 'LineWidth',2);

    txt = sprintf('g = %.4f +/- %.4f', m, s);
    text(size(img,2)/2, 15, txt, ...
        'Color','r', ...
        'FontSize',14, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top');
end
function [m, s] = interactive_roi_stats_apply(img, gClim, figTitle, pos)
    figure('Name', figTitle, 'Color', 'w');
    imagesc(img);
    axis image off;
    colormap parula;
    colorbar;
    clim(gClim);
    title(figTitle);

    hold on;
    rectangle('Position', pos, 'EdgeColor','r', 'LineWidth',2);

    [m, s] = roi_stats_from_position(img, pos);

    txt = sprintf('g = %.4f +/- %.4f', m, s);
    text(size(img,2)/2, 15, txt, ...
        'Color','r', ...
        'FontSize',14, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top');
end
function [k_img, k_ref] = read_twix_acc(fileName, opts)
    twix = mapVBVD(fileName);

    if iscell(twix)
        raids = twix;
    else
        raids = {twix};
    end

    chosenRaid = NaN;
    raw_img = [];
    raw_ref = [];

    for ir = 1:numel(raids)
        r = raids{ir};
        if isfield(r, 'image') && isfield(r, 'refscan')
            try
                obj_img = r.image;
                obj_ref = r.refscan;

                if opts.doRemoveOS
                    obj_img.flagRemoveOS = 1;
                    obj_ref.flagRemoveOS = 1;
                end

                tmp_img = obj_img();
                tmp_ref = obj_ref();

                if ~isempty(tmp_img) && ~isempty(tmp_ref)
                    raw_img = tmp_img;
                    raw_ref = tmp_ref;
                    chosenRaid = ir;
                    break;
                end
            catch
            end
        end
    end

    if isempty(raw_img) || isempty(raw_ref)
        error('Could not find readable .image + .refscan objects in %s', fileName);
    end

    fprintf('  read_twix_acc: using raid %d\n', chosenRaid);

    raw_img = permute(raw_img, [2,1,3,8,4,5,6,7]);
    raw_ref = permute(raw_ref, [2,1,3,8,4,5,6,7]);

    raw_img = squeeze(raw_img);
    raw_ref = squeeze(raw_ref);

    k_img = ensure_chanfirst(raw_img);
    k_ref = ensure_chanfirst(raw_ref);
end

function k = ensure_dim3_channels(x)
    % Goal: [Nx Ny nCha nSl]
    s = size(x);
    while numel(s) < 4
        s(end+1) = 1;
    end

    % Heuristic: if 3rd dim small, assume already [Nx Ny nCha nSl]
    if s(3) <= 128
        k = reshape(x, s(1), s(2), s(3), []);
        return;
    end

    % Try to find a small channel dimension
    chCandidates = find(s <= 128 & s > 1);
    if isempty(chCandidates)
        error('Cannot infer channel dimension for nonacc image.');
    end

    % Prefer dim 3 or 2
    pref = [3 2 4 1];
    chDim = chCandidates(find(ismember(pref, chCandidates), 1, 'first'));
    if isempty(chDim)
        chDim = chCandidates(1);
    end

    other = setdiff(1:numel(s), chDim, 'stable');
    tmp = permute(x, [other(1) other(2) chDim other(3:end)]);
    s2 = size(tmp);
    while numel(s2) < 4
        s2(end+1) = 1;
    end
    k = reshape(tmp, s2(1), s2(2), s2(3), []);
end

function k = ensure_chanfirst(x)
    % Goal: [nCha Nx Ny nSl]
    s = size(x);
    while numel(s) < 4
        s(end+1) = 1;
    end

    if s(1) <= 128
        k = reshape(x, s(1), s(2), s(3), []);
        return;
    end

    chCandidates = find(s <= 128 & s > 1);
    if isempty(chCandidates)
        error('Cannot infer channel dimension for accelerated data.');
    end

    pref = [1 2 3 4];
    chDim = chCandidates(find(ismember(pref, chCandidates), 1, 'first'));
    if isempty(chDim)
        chDim = chCandidates(1);
    end

    other = setdiff(1:numel(s), chDim, 'stable');
    tmp = permute(x, [chDim other]);
    s2 = size(tmp);
    while numel(s2) < 4
        s2(end+1) = 1;
    end
    k = reshape(tmp, s2(1), s2(2), s2(3), []);
end

function k_w = prewhiten_kspace_dim3(k, Psi)
    % k: [Nx Ny nCha nSl]
    [Nx, Ny, nCha, nSl] = size4d(k);

    L = chol(Psi, 'lower');
    W = L \ eye(nCha);

    tmp = permute(k, [3 1 2 4]);         % [nCha Nx Ny nSl]
    tmp = reshape(tmp, nCha, []);
    tmp_w = W * tmp;
    tmp_w = reshape(tmp_w, [nCha Nx Ny nSl]);
    k_w = permute(tmp_w, [2 3 1 4]);     % [Nx Ny nCha nSl]
end

function k_w = prewhiten_kspace_dim1(k, Psi)
    % k: [nCha Nx Ny nSl]
    [nCha, Nx, Ny, nSl] = size4d_chanfirst(k);

    L = chol(Psi, 'lower');
    W = L \ eye(nCha);

    tmp = reshape(k, nCha, []);
    tmp_w = W * tmp;
    k_w = reshape(tmp_w, [nCha Nx Ny nSl]);
end

function img = ifft2c_dim3(k)
    % k: [Nx Ny nCha nSl]
    [Nx, Ny, nCha, nSl] = size4d(k);
    img = zeros(Nx, Ny, nCha, nSl, 'like', k);

    for s = 1:nSl
        for c = 1:nCha
            kc = k(:,:,c,s);           % [Nx Ny]
            kc = fftshift(kc);
            ic = ifft2(kc);            % 2-D IFFT only
            ic = fftshift(ic);
            img(:,:,c,s) = ic;
        end
    end
end

function img = ifft2c_dim1_to_dim3(k)
    % k: [nCha Nx Ny nSl] → img: [Nx Ny nCha nSl]
    [nCha, Nx, Ny, nSl] = size4d_chanfirst(k);
    img = zeros(Nx, Ny, nCha, nSl, 'like', k);

    for s = 1:nSl
        for c = 1:nCha
            kc = squeeze(k(c,:,:,s));  % [Nx Ny]
            kc = fftshift(kc);
            ic = ifft2(kc);            % 2-D IFFT only
            ic = fftshift(ic);
            img(:,:,c,s) = ic;
        end
    end
end

function out = rss_combine(imgAbs)
    % imgAbs: [Nx Ny nCha nSl]
    out = sqrt(sum(imgAbs.^2, 3));
end

function k_noisy = add_white_noise_dim3(k)
    % k: [Nx Ny nCha nSl]
    sz = size(k);
    noise = (randn(sz, 'like', real(k)) + 1i*randn(sz, 'like', real(k))) / sqrt(2);
    k_noisy = k + noise;
end

function k_noisy = add_white_noise_dim1(k)
    % k: [nCha Nx Ny nSl]
    sz = size(k);
    noise = (randn(sz, 'like', real(k)) + 1i*randn(sz, 'like', real(k))) / sqrt(2);
    k_noisy = k + noise;
end
function pos = customWaitROI(hROI)
    l = addlistener(hROI,'ROIClicked',@clickCallback);
    uiwait;
    delete(l);
    pos = hROI.Position;

    function clickCallback(~,evt)
        if strcmp(evt.SelectionType,'double')
            uiresume;
        end
    end
end
function [m, s, pos] = interactive_roi_stats(img, gClim, figTitle)
    figure('Name',figTitle,'Color','w');
    imagesc(img);
    axis image off;
    colormap parula;
    colorbar;
    clim(gClim);
    title(figTitle);

    h = drawrectangle('Color','r','LineWidth',1.5);
    pos = round(customWaitROI(h));

    [m, s] = roi_stats_from_position(img, pos);

    hold on;
    rectangle('Position', pos, 'EdgeColor','r', 'LineWidth',2);
    txt = sprintf('g = %.4f +/- %.4f', m, s);
    text(size(img,2)/2, 15, txt, 'Color','r', 'FontSize',14, ...
        'FontWeight','bold', 'HorizontalAlignment','center', ...
        'VerticalAlignment','top');
end

function [m, s] = roi_stats_from_position(img, pos)
    x1 = max(1, pos(1));
    y1 = max(1, pos(2));
    x2 = min(size(img,2), x1 + pos(3) - 1);
    y2 = min(size(img,1), y1 + pos(4) - 1);

    roi = img(y1:y2, x1:x2);
    roi = roi(~isnan(roi) & ~isinf(roi));

    if isempty(roi)
        m = NaN;
        s = NaN;
    else
        m = mean(roi);
        s = std(roi);
    end
end

function sl = pick_slice(nSl, mode)
    switch lower(mode)
        case 'central'
            sl = ceil(nSl/2);
        otherwise
            sl = ceil(nSl/2);
    end
end

function apply_display_clim(img, opts)
    if strcmpi(opts.displayClimMode, 'manual') && ~isempty(opts.displayClim)
        clim(opts.displayClim);
    else
        vals = img(isfinite(img));
        if ~isempty(vals)
            clim([0 prctile(vals, 99.5)]);
        end
    end
end

function [a,b,c,d] = size4d(x)
    s = size(x);
    while numel(s) < 4
        s(end+1) = 1;
    end
    a = s(1); b = s(2); c = s(3); d = s(4);
end

function [a,b,c,d] = size4d_chanfirst(x)
    s = size(x);
    while numel(s) < 4
        s(end+1) = 1;
    end
    a = s(1); b = s(2); c = s(3); d = s(4);
end

function kScaled = apply_channel_scale_dim3(k, scaleVec)
    % k: [Nx Ny nCha nSl]
    scaleVec = reshape(scaleVec, 1, 1, [], 1);
    kScaled = k .* scaleVec;
end

function kScaled = apply_channel_scale_dim1(k, scaleVec)
    % k: [nCha Nx Ny nSl]
    scaleVec = reshape(scaleVec, [], 1, 1, 1);
    kScaled = k .* scaleVec;
end

