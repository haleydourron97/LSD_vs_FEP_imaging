%% FEP-HC classifiers applied to Basel LSD-Placebo (mirror of LSD_on_FEP.m, the LSD -> FEP direction)
%   1. Load the Basel LSD/Placebo data and the Schaefer100+Tian38 edge sets
%   2. Load the FEP-HC averaged PLS models (1, 2, 3 components)
%      + each model's ORIGINAL within-FEP-HC d' (for context; from FEP_HC_Classifier.m final tables)
%   3. Settings
%   4. Apply to Basel for every residualization (train / local)
%      x z-scoring (train_zscore / within_zscore) x number of components (1 / 2 / 3)
%      = the 4 pipelines (A-D) in the cross-application sensitivity supplement
%   5. Summary tables: by number of components, median criterion c per pipeline
%
% MAIN ANALYSIS (main text):  1 PLS component, 'train' residualization (FEP-HC covariate betas)
%                             + 'within_zscore' (z-scored on Basel, label-free), as in the
%                             manuscript Methods. 1-component models are primary because the
%                             2-component cross-application results were related to motion
%                             (Supplementary Tables S5-S6). Same as the LSD -> FEP direction.
%                             Saved to <out_dir>/Main.
% SUPPLEMENT:                 every other component count and pipeline (Pipelines B-D). Saved to <out_dir>/Supplement.
% Model set: the 10 FEP-HC network-interaction classifiers FDR-significant at BOTH 1 and 2
%   components (Table 1) + the full connectome -> FDR across 11.
%
% Within-subject design (one LSD + one Placebo scan per person, 76 pairs):
%   Hit          = LSD scan classified FEP-like
%   False alarm  = Placebo scan classified FEP-like
%   d'           = z(Hit) - z(FA), log-linear corrected
%   Criterion c  = -(z(Hit) + z(FA)) / 2   (c < 0: too many FEP-like calls; c > 0: too many HC-like)
%   rho_Score_FD = Spearman correlation of the FEP-likeness score with mean FD, within LSD scans
%                  and within Placebo scans (motion check, Supplementary Table S5)
% Inference: within-subject label swaps (5,000; a swap flips that subject's LSD/Placebo labels),
%            TWO-SIDED for d' (LSD more OR less FEP-like; chance = 0). FDR (BH) across the models,
%            separately for every pipeline x ncomp.
% Classifier output: 1 = FEP-like, 0 = HC-like. Labels: 1 = LSD, 0 = Placebo. Covariates: [Age, Male, Mean_FD].

%% =========================================================================
% 1. LOAD BASEL DATA + EDGE SETS
% =========================================================================
basel_output_dir = '/Volumes/toshiba/LSD_November11/LSD_BASELS/OutputBaselOnly/schaeferSubcortical_Nov17';
fep_output_dir   = '/Volumes/toshiba/LSD_November11/FEPModels/Output';
edge_file        = '/Volumes/toshiba/LSD_November11/Within_Between_allEdge/Schaefer100_Tian38/edge_sets_and_labels.mat';
out_dir          = '/Volumes/toshiba/LSD_November11/FEPonLSD';
assert(isfolder(basel_output_dir) && isfolder(fep_output_dir), 'Folders not found - is the toshiba drive mounted?');
if ~exist(fullfile(out_dir, 'Main'), 'dir'),       mkdir(fullfile(out_dir, 'Main')); end
if ~exist(fullfile(out_dir, 'Supplement'), 'dir'), mkdir(fullfile(out_dir, 'Supplement')); end

load(fullfile(basel_output_dir, 'BASEL_DATASETS_sfc_mat_LSD_vs_Placebo.mat'),           'sfc_mat');
load(fullfile(basel_output_dir, 'BASEL_DATASETS_covariates_LSD_vs_Placebo.mat'),        'covariates');   % [Age, Male, Mean_FD]
load(fullfile(basel_output_dir, 'BASEL_DATASETS_label_vector_LSD_vs_Placebo.mat'),      'label_vector'); % 1 = LSD, 0 = Placebo
load(fullfile(basel_output_dir, 'BASEL_DATASETS_subject_id_vector_LSD_vs_Placebo.mat'), 'subject_id_vector');
subject_id_vector = string(subject_id_vector(:));  label_vector = double(label_vector(:));

E = load(edge_file, 'edge_sets', 'model_labels');
all_net_edges = E.edge_sets;  model_labels = cellstr(E.model_labels);  model_labels = model_labels(:);
clear E

nScan = numel(label_vector);
assert(size(sfc_mat, 3) == nScan && size(covariates, 1) == nScan && numel(subject_id_vector) == nScan, 'Basel scan counts differ');
assert(size(covariates, 2) == 3 && ~any(isnan(covariates(:))), 'Covariates must be [Age, Male, Mean_FD] without NaNs');
assert(max(cellfun(@(e) max(e(:)), all_net_edges)) <= size(sfc_mat, 1), 'Edge sets exceed matrix size');

% --- Pairing: each subject's LSD row and Placebo row ---
[subs, ~, sidx] = unique(subject_id_vector, 'stable');  nS = numel(subs);
lsd = accumarray(sidx(label_vector == 1), find(label_vector == 1), [nS 1]);
plc = accumarray(sidx(label_vector == 0), find(label_vector == 0), [nS 1]);
assert(all(lsd > 0) && all(plc > 0) && numel(unique([lsd; plc])) == nScan, 'Every subject needs one LSD and one Placebo scan');
fd = covariates(:, 3);
[~, p_fd] = ttest(fd(lsd), fd(plc));
fprintf('Basel: %d subjects (%d scans) | mean FD LSD = %.3f, Placebo = %.3f (paired t-test p = %.3g)\n', ...
    nS, nScan, mean(fd(lsd)), mean(fd(plc)), p_fd);

%% =========================================================================
% 2. SETTINGS
% =========================================================================
ncomp_list   = [1 2 3];
resid_modes  = {'train', 'local'};
zscore_modes = {'train_zscore', 'within_zscore'};
n_perm       = 5000;

% MAIN analysis
PRIMARY_NCOMP  = 1;                 % 1-component models (2-component results related to motion)
PRIMARY_RESID  = 'train';           % FEP-HC covariate betas
PRIMARY_ZSCORE = 'within_zscore';   % z-scored on Basel (label-free)

% The 10 FEP-HC network interactions FDR-significant at BOTH 1 and 2 components (Table 1;
% listed in FEP_HC_SignificantFDR_1and2comp.csv) + the full connectome
MODEL_SET = 'core11';
transfer_models = { ...
    'Between-SAL B-DN C',  'Between-FPN C-DN C',  'Between-DN C-TPar', ...
    'Between-LIM B-FPN C', 'Between-SMN A-DN C',  'Between-SAL B-FPN B', 'Between-SAL B-AMY', ...
    'Between-FPN C-DN B',  'Between-DN B-DN C',   'Between-LIM B-FPN B', ...
    'FullConnectome'};
[found, sel_idx] = ismember(transfer_models, model_labels);
assert(all(found), 'Not found in model_labels: %s', strjoin(transfer_models(~found), ', '));
nM = numel(sel_idx);
is_main = @(T) T.NComp == PRIMARY_NCOMP & T.ResidMode == PRIMARY_RESID & T.ZscoreMode == PRIMARY_ZSCORE;

% Helpers
z_rate = @(k, n) norminv((k + 0.5) ./ (n + 1));                                                   % log-linear corrected
p_fun  = @(null, obs, ctr) (sum(abs(null - ctr) >= abs(obs - ctr) - 1e-12) + 1) / (numel(null) + 1);  % two-sided
bh     = @(p) min(1, min((p(:)' * numel(p) ./ sum(p(:) <= p(:)', 1)) ./ (p(:)' >= p(:)), [], 2)); % BH q-values

%% =========================================================================
% 3. LOAD FEP-HC AVERAGED MODELS + ORIGINAL WITHIN-FEP-HC d'
% =========================================================================
FEPm = cell(1, max(ncomp_list));
for nc = ncomp_list
    f = fullfile(fep_output_dir, sprintf('AveragedPLSModels_FEPvsHC_%dcomp.mat', nc));
    assert(isfile(f), 'Missing: %s', f);
    FEPm{nc} = load(f, 'avg_BETA_final', 'avg_B_cov_all', 'avg_x_mean_all', 'avg_x_std_all', 'model_labels', 'max_ncomp');
    assert(FEPm{nc}.max_ncomp == nc, '%s was saved with %d components', f, FEPm{nc}.max_ncomp);
    assert(isequal(cellstr(FEPm{nc}.model_labels(:)), model_labels), 'FEP %dcomp model order differs from the edge-set file', nc);
end
fprintf('Loaded FEP-HC models for %s components | %d edge sets applied (%s)\n', mat2str(ncomp_list), nM, MODEL_SET);

% Within-FEP-HC d', p, q, hit/FA (written by the final-table section of FEP_HC_Classifier.m)
FEPD = table();
for nc = ncomp_list
    f_final = fullfile(fep_output_dir, sprintf('FEP_FinalTable_Dprime_Perm_p_Hit_FA_%dcomp.csv', nc));
    assert(isfile(f_final), 'Missing %s - run the final-table section of FEP_HC_Classifier.m', f_final);
    T0 = readtable(f_final, 'TextType', 'string');
    FEPD = [FEPD; table(T0.Model, repmat(nc, height(T0), 1), T0.Dprime, T0.p_perm, T0.q_FDR, T0.Hit_pct, T0.FalseAlarm_pct, ...
        'VariableNames', {'Model', 'NComp', 'FEP_Dprime', 'FEP_Dprime_p', 'FEP_Dprime_q', 'FEP_Hit_pct', 'FEP_FA_pct'})]; %#ok<AGROW>
end
assert(all(ismember(string(transfer_models), FEPD.Model)), 'Some transferred models are missing from the FEP final tables');

%% =========================================================================
% 4. APPLY TO BASEL
% =========================================================================
% Scans reordered as an LSD block followed by a Placebo block (same subject order in both)
rows = [lsd; plc];
il   = (1:nS)';  ip = (nS + 1:2 * nS)';
ys   = [ones(nS, 1); zeros(nS, 1)];
n1   = nS;  n0 = nS;

% Within-subject swaps (same for every model and pipeline): a swap flips both scans of that subject
rng(42);  flips = rand(nS, n_perm) < 0.5;
perm_ys = double(xor(ys, [flips; flips]));                              % [scans x n_perm]

cov_X  = [ones(2 * nS, 1), covariates(rows, :)];                        % [Intercept, Age, Male, FD]
fd_s   = fd(rows);
subj_s = subject_id_vector(rows);
cond_s = [repmat("LSD", nS, 1); repmat("Placebo", nS, 1)];

Xall = reshape(sfc_mat, [], nScan)';
Xr = cell(nM, 1);
for j = 1:nM
    e = all_net_edges{sel_idx(j)};
    Xr{j} = Xall(rows, sub2ind(size(sfc_mat, [1 2]), e(:, 1), e(:, 2)));
end
clear Xall

metric_names = {'N_LSD', 'N_Placebo', 'LSD_FEPlike', 'Placebo_FEPlike', 'Hit_pct_LSD', 'FalseAlarm_pct_Placebo', ...
                'Dprime', 'Dprime_p', 'Criterion_c', ...
                'rho_Score_FD_LSD', 'rho_Score_FD_Placebo'};

summary = table();  per_scan = table();
for rm = 1:numel(resid_modes)
    resid_mode = resid_modes{rm};
    for nc = ncomp_list
        M = FEPm{nc};
        for zm = 1:numel(zscore_modes)
            zmode = zscore_modes{zm};
            v = nan(nM, numel(metric_names));
            for j = 1:nM
                inet = sel_idx(j);
                B = M.avg_B_cov_all{inet};  beta = M.avg_BETA_final{inet};  X = Xr{j};
                assert(numel(beta) == size(X, 2) + 1, '%s: weights/edges mismatch', model_labels{inet});

                % 1. Residualize
                switch resid_mode
                    case 'train',  R = X - cov_X * B;                  % FEP-HC covariate betas (frozen)
                    case 'local',  R = X - cov_X * (cov_X \ X);        % Basel's own betas
                end
                % 2. Z-score
                switch zmode
                    case 'train_zscore',  mu = M.avg_x_mean_all{inet};  sd = M.avg_x_std_all{inet};
                    case 'within_zscore', mu = mean(R, 1);              sd = std(R, 0, 1);   % labels not used
                end
                sd(sd == 0) = 1;
                % 3. Score: 1 = FEP-like
                s = [ones(2 * nS, 1), (R - mu) ./ sd] * beta;
                c = double(s >= 0.5);

                % 4. Observed metrics
                hits = sum(c(il));  fas = sum(c(ip));
                zH = z_rate(hits, n1);  zF = z_rate(fas, n0);
                dp   = zH - zF;
                crit = -0.5 * (zH + zF);

                % 5. Permutation null for d' (within-subject swaps)
                null_dp = z_rate(sum(c == 1 & perm_ys == 1, 1), n1) - z_rate(sum(c == 1 & perm_ys == 0, 1), n0);

                % Motion: does the FEP-likeness score track FD within each condition?
                rho_lsd = corr(s(il), fd_s(il), 'Type', 'Spearman');
                rho_plc = corr(s(ip), fd_s(ip), 'Type', 'Spearman');

                v(j, :) = [n1, n0, hits, fas, 100 * hits / n1, 100 * fas / n0, ...
                           dp, p_fun(null_dp, dp, 0), crit, ...
                           rho_lsd, rho_plc];

                % Per-scan classifications
                cls = repmat("HC-like", 2 * nS, 1);  cls(c == 1) = "FEP-like";
                per_scan = [per_scan; table(subj_s, cond_s, repmat(string(transfer_models{j}), 2 * nS, 1), ...
                    repmat(nc, 2 * nS, 1), repmat(string(resid_mode), 2 * nS, 1), repmat(string(zmode), 2 * nS, 1), ...
                    fd_s, s, cls, 'VariableNames', {'SubjectID', 'Condition', 'Model', 'NComp', 'ResidMode', ...
                    'ZscoreMode', 'MeanFD', 'Score', 'Classification'})]; %#ok<AGROW>
            end

            T = array2table(v, 'VariableNames', metric_names);
            T.Dprime_q = bh(T.Dprime_p);
            T = movevars(T, 'Dprime_q', 'After', 'Dprime_p');
            info = table(repmat("Basel", nM, 1), string(transfer_models(:)), repmat(nc, nM, 1), ...
                         repmat(string(resid_mode), nM, 1), repmat(string(zmode), nM, 1), ...
                'VariableNames', {'Dataset', 'Model', 'NComp', 'ResidMode', 'ZscoreMode'});
            T = [info, T];
            summary = [summary; T]; %#ok<AGROW>

            main_tag = '';
            if nc == PRIMARY_NCOMP && strcmp(resid_mode, PRIMARY_RESID) && strcmp(zmode, PRIMARY_ZSCORE)
                main_tag = '   <<< MAIN ANALYSIS';
            end
            fprintf('\n=== FEP-HC models on Basel | resid %s | %d comp | %s ===%s\n', resid_mode, nc, zmode, main_tag);
            fprintf('  two-sided d'' q < .05: %d of %d (%d LSD more FEP-like, %d less)\n', ...
                sum(T.Dprime_q < .05), nM, sum(T.Dprime_q < .05 & T.Dprime > 0), sum(T.Dprime_q < .05 & T.Dprime < 0));
            disp(T(:, {'Model', 'Hit_pct_LSD', 'FalseAlarm_pct_Placebo', 'Dprime', 'Criterion_c', 'Dprime_q', ...
                       'rho_Score_FD_LSD', 'rho_Score_FD_Placebo'}));
        end
    end
end

% Add each model's original within-FEP-HC d' (row order kept)
[tf, loc] = ismember(strcat(summary.Model, "|", string(summary.NComp)), strcat(FEPD.Model, "|", string(FEPD.NComp)));
assert(all(tf), 'FEP context rows missing');
summary = [summary, FEPD(loc, {'FEP_Dprime', 'FEP_Dprime_p', 'FEP_Dprime_q', 'FEP_Hit_pct', 'FEP_FA_pct'})];
summary = movevars(summary, {'FEP_Dprime', 'FEP_Dprime_p', 'FEP_Dprime_q', 'FEP_Hit_pct', 'FEP_FA_pct'}, 'After', 'ZscoreMode');

% --- Save: MAIN and SUPPLEMENT ---
main_csv = fullfile(out_dir, 'Main', sprintf('FEPonLSD_%s_MAIN_%dcomp_resid-%s_%s.csv', ...
    MODEL_SET, PRIMARY_NCOMP, PRIMARY_RESID, PRIMARY_ZSCORE));
writetable(summary(is_main(summary), :), main_csv);
supp_csv = fullfile(out_dir, 'Supplement', sprintf('FEPonLSD_%s_AllModes_1-2-3comp.csv', MODEL_SET));
writetable(summary, supp_csv);
writetable(per_scan, fullfile(out_dir, 'Supplement', sprintf('FEPonLSD_%s_PerScan_Classification_AllModes.csv', MODEL_SET)));
fprintf('\nSaved MAIN:       %s\nSaved SUPPLEMENT: %s\n', main_csv, supp_csv);

%% =========================================================================
% 5a. COMPARISON ACROSS COMPONENT COUNTS (one wide table per pipeline)
% =========================================================================
ncomp_str = strjoin(arrayfun(@num2str, ncomp_list, 'UniformOutput', false), '-');
for rm = 1:numel(resid_modes)
    for zm = 1:numel(zscore_modes)
        Csel = summary(summary.ResidMode == resid_modes{rm} & summary.ZscoreMode == zscore_modes{zm}, :);
        W = table(string(transfer_models(:)), 'VariableNames', {'Model'});
        fprintf('\n=== resid %s | %s: by number of components ===\n', resid_modes{rm}, zscore_modes{zm});
        for nc = ncomp_list
            Tk = Csel(Csel.NComp == nc, :);
            assert(isequal(Tk.Model, W.Model), 'Model order differs (%dcomp)', nc);
            t = sprintf('_%dcomp', nc);
            W.(['FEP_Dprime' t])             = Tk.FEP_Dprime;
            W.(['FEP_Dprime_q' t])           = Tk.FEP_Dprime_q;
            W.(['Hit_pct_LSD' t])            = Tk.Hit_pct_LSD;
            W.(['FalseAlarm_pct_Placebo' t]) = Tk.FalseAlarm_pct_Placebo;
            W.(['Dprime' t])                 = Tk.Dprime;
            W.(['Criterion_c' t])            = Tk.Criterion_c;
            W.(['Dprime_q' t])               = Tk.Dprime_q;
            fc = Tk.Model == "FullConnectome";
            if any(fc)
                fprintf('%d comp: full connectome d'' = %.2f, c = %.2f | mean |c| = %.2f | d'' q<.05: %d/%d\n', ...
                    nc, Tk.Dprime(fc), Tk.Criterion_c(fc), mean(abs(Tk.Criterion_c)), sum(Tk.Dprime_q < .05), nM);
            end
        end
        writetable(W, fullfile(out_dir, 'Supplement', sprintf('FEPonLSD_%s_resid-%s_%s_CompareNcomp_%scomp.csv', ...
            MODEL_SET, resid_modes{rm}, zscore_modes{zm}, ncomp_str)));
    end
end

%% =========================================================================
% 5b. MEDIAN CRITERION c FOR EVERY PIPELINE
% =========================================================================
CritSummary = table();
for nc = ncomp_list
    for rm = 1:numel(resid_modes)
        for zm = 1:numel(zscore_modes)
            cvals = summary.Criterion_c(summary.NComp == nc & summary.ResidMode == resid_modes{rm} & ...
                                        summary.ZscoreMode == zscore_modes{zm});
            CritSummary = [CritSummary; table(nc, string(resid_modes{rm}), string(zscore_modes{zm}), numel(cvals), ...
                median(cvals), median(abs(cvals)), iqr(cvals), min(cvals), max(cvals), ...
                'VariableNames', {'NComp', 'ResidMode', 'ZscoreMode', 'NModels', ...
                                  'Median_c', 'Median_abs_c', 'IQR_c', 'Min_c', 'Max_c'})]; %#ok<AGROW>
        end
    end
end
CritSummary.Rank_abs_c = nan(height(CritSummary), 1);
for nc = ncomp_list
    idx = find(CritSummary.NComp == nc);
    [~, ord] = sort(CritSummary.Median_abs_c(idx));
    CritSummary.Rank_abs_c(idx(ord)) = (1:numel(idx))';
    fprintf('\n=== Median criterion c | FEP-HC models on Basel | %d comp ===\n', nc);
    fprintf('%-4s  %-7s %-14s %9s %10s %7s %15s\n', 'Rank', 'Resid', 'Z-score', 'Median c', 'Median |c|', 'IQR', 'Range');
    sub = sortrows(CritSummary(idx, :), 'Rank_abs_c');
    for k = 1:height(sub)
        fprintf('%-4d  %-7s %-14s %9.2f %10.2f %7.2f   [%5.2f, %5.2f]\n', sub.Rank_abs_c(k), ...
            sub.ResidMode(k), sub.ZscoreMode(k), sub.Median_c(k), sub.Median_abs_c(k), ...
            sub.IQR_c(k), sub.Min_c(k), sub.Max_c(k));
    end
end
writetable(CritSummary, fullfile(out_dir, 'Supplement', sprintf('FEPonLSD_%s_CriterionC_ByPipeline_%scomp.csv', MODEL_SET, ncomp_str)));

save(fullfile(out_dir, 'Supplement', sprintf('FEPonLSD_%s_AllResults.mat', MODEL_SET)), 'summary', 'per_scan', ...
    'CritSummary', 'ncomp_list', 'resid_modes', 'zscore_modes', 'n_perm', 'flips', 'transfer_models', ...
    'MODEL_SET', 'PRIMARY_NCOMP', 'PRIMARY_RESID', 'PRIMARY_ZSCORE', '-v7.3');

%% =========================================================================
% MAIN ANALYSIS summary (for the main text)
% =========================================================================
Tm = summary(is_main(summary), :);
fprintf('\n################ MAIN ANALYSIS: FEP-HC models on Basel | %d comp | resid %s | %s ################\n', ...
    PRIMARY_NCOMP, PRIMARY_RESID, PRIMARY_ZSCORE);
fprintf('FDR across %d, two-sided: d'' q < .05 in %d (%d LSD more FEP-like, %d less) | median c = %.2f\n', ...
    height(Tm), sum(Tm.Dprime_q < .05), sum(Tm.Dprime_q < .05 & Tm.Dprime > 0), sum(Tm.Dprime_q < .05 & Tm.Dprime < 0), ...
    median(Tm.Criterion_c));
disp(sortrows(Tm(:, {'Model', 'FEP_Dprime', 'FEP_Dprime_q', 'Hit_pct_LSD', 'FalseAlarm_pct_Placebo', 'Dprime', ...
                     'Criterion_c', 'Dprime_q'}), 'Dprime', 'descend'));
fprintf('\nDone. All results in: %s\n', out_dir);
