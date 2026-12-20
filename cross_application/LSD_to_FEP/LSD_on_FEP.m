%% LSD-Placebo classifiers applied to FEP-HC
%   1. Load FEP-HC data and the Schaefer100+Tian38 edge sets
%   2. Settings 
%   3. Load the Basel averaged LSD-Placebo PLS models (1, 2, 3 components)
%      + each model's ORIGINAL within-Basel d' (for context)
%   4. Apply to FEP-HC for every residualization (train / local)
%      x z-scoring (train_zscore / within_zscore) x number of components (1 / 2 / 3)
%      = the 4 pipelines (A-D) in the cross-application sensitivity supplement
%   5. Summary tables: by number of components, median criterion c per pipeline
%
% MAIN ANALYSIS (main text):  1 PLS component, 'train' residualization (Basel covariate betas)
%                             + 'within_zscore' (z-scored on FEP-HC, label-free), as in the
%                             manuscript Methods. 1-component models are primary because the
%                             2-component cross-application results were related to motion
%                             (Supplementary Tables S5-S6). Same as the FEP -> LSD direction.
%                             Saved to <out_dir>/Main.
% SUPPLEMENT:                 every other component count and pipeline (Pipelines B-D). Saved to <out_dir>/Supplement.
% Model set: the same 11 network interactions as FEP -> LSD: the 10 FEP-HC network-interaction
%   classifiers FDR-significant at BOTH 1 and 2 components (Table 1) + the full connectome
%
% Between-subject design (one scan per person):
%   Hit         = FEP participant classified LSD-like
%   False alarm = HC participant classified LSD-like
%   d'          = z(Hit) - z(FA), log-linear corrected
%   Criterion c = -(z(Hit) + z(FA)) / 2   (c < 0: too many LSD-like calls; c > 0: too many Placebo-like)
%   rho_Score_FD = Spearman correlation of the LSD-likeness score with mean FD, within FEP and
%                 within HC (motion check, Supplementary Table S6)
% Inference: FEP/HC labels permuted across participants (5,000), TWO-SIDED for d' (FEP more OR
%            less LSD-like; chance = 0). FDR (BH) across the models, separately for every
%            pipeline x ncomp.
% Classifier output: 1 = LSD-like, 0 = Placebo-like.

%% =========================================================================
% 1. LOAD FEP-HC DATA + EDGE SETS
% =========================================================================
fep_output_dir       = '/Volumes/toshiba/LSD_November11/FEPModels/Output';
basel_output_dir     = '/Volumes/toshiba/LSD_November11/LSD_BASELS/OutputBaselOnly/schaeferSubcortical_Nov17';
basel_output_dirPerm = '/Users/haldo67/Desktop/FEP_LSD_Classifers/Basel_PermuatationOutput';
edge_file            = '/Volumes/toshiba/LSD_November11/Within_Between_allEdge/Schaefer100_Tian38/edge_sets_and_labels.mat';
out_dir              = '/Volumes/toshiba/LSD_November11/LSDonFEP';
assert(isfolder(fep_output_dir) && isfolder(basel_output_dir), 'Folders not found - is the toshiba drive mounted?');
assert(isfolder(basel_output_dirPerm), 'Basel permutation folder not found: %s', basel_output_dirPerm);
if ~exist(fullfile(out_dir, 'Main'), 'dir'),       mkdir(fullfile(out_dir, 'Main')); end
if ~exist(fullfile(out_dir, 'Supplement'), 'dir'), mkdir(fullfile(out_dir, 'Supplement')); end

tag = 'FEP_DATASETS_combinedsubcorticalOnly_NO_GSR';
load(fullfile(fep_output_dir, [tag '_sfc_mat_FEP_vs_HC.mat']),           'sfc_mat');
load(fullfile(fep_output_dir, [tag '_covariates_FEP_vs_HC.mat']),        'covariates');          % [Age, Male, Mean_FD]
load(fullfile(fep_output_dir, [tag '_label_vector_FEP_vs_HC.mat']),      'label_vector');        % 1 = FEP, 0 = HC
load(fullfile(fep_output_dir, [tag '_subject_id_vector_FEP_vs_HC.mat']), 'subject_id_vector');
label_vector = double(label_vector(:));
subj_str     = "sub-" + string(subject_id_vector(:));
group        = repmat("HC", numel(label_vector), 1);  group(label_vector == 1) = "FEP";

E = load(edge_file, 'edge_sets', 'model_labels');
all_net_edges = E.edge_sets;  model_labels = cellstr(E.model_labels);  model_labels = model_labels(:);
clear E

nSub = numel(label_vector);
assert(size(sfc_mat, 3) == nSub && size(covariates, 1) == nSub && numel(subj_str) == nSub, 'FEP-HC counts differ');
assert(size(covariates, 2) == 3, 'Covariates must be [Age, Male, Mean_FD]');
assert(~any(isnan(covariates(:))), 'NaNs in FEP-HC covariates - residualization would fail');
assert(max(cellfun(@(e) max(e(:)), all_net_edges)) <= size(sfc_mat, 1), 'Edge sets exceed matrix size');
n1 = sum(label_vector == 1);  n0 = sum(label_vector == 0);
fd = covariates(:, 3);
[~, p_fd] = ttest2(fd(label_vector == 1), fd(label_vector == 0));
fprintf('FEP-HC: %d FEP | %d HC | mean FD FEP = %.3f, HC = %.3f (t-test p = %.3g)\n', n1, n0, ...
    mean(fd(label_vector == 1)), mean(fd(label_vector == 0)), p_fd);

%% =========================================================================
% 2. SETTINGS
% =========================================================================
ncomp_list   = [1 2 3];
resid_modes  = {'train', 'local'};
zscore_modes = {'train_zscore', 'within_zscore'};
n_perm       = 5000;

% MAIN analysis 
PRIMARY_NCOMP  = 1;                 % 1-component models (2-component results related to motion)
PRIMARY_RESID  = 'train';           % Basel covariate betas
PRIMARY_ZSCORE = 'within_zscore';   % z-scored on FEP-HC (label-free)

% Which edge sets to apply:
%   'core11'    = the same 11 as FEP -> LSD: the 10 FEP-HC network interactions FDR-significant
%                 at BOTH 1 and 2 components (Table 1; listed in FEP_HC_SignificantFDR_1and2comp.csv)
%                 + the full connectome
%   'basel_fdr' = sets whose Basel LSD classifier is FDR-significant (q < .05) at PRIMARY_NCOMP -
%                 selected on Basel only, so FEP-HC is an independent test
MODEL_SET = 'core11';
switch MODEL_SET
    case 'core11'
        transfer_models = { ...
            'Between-SAL B-DN C',  'Between-FPN C-DN C',  'Between-DN C-TPar', ...
            'Between-LIM B-FPN C', 'Between-SMN A-DN C',  'Between-SAL B-FPN B', 'Between-SAL B-AMY', ...
            'Between-FPN C-DN B',  'Between-DN B-DN C',   'Between-LIM B-FPN B', ...
            'FullConnectome'};
    case 'basel_fdr'
        P = readtable(fullfile(basel_output_dirPerm, sprintf('BASEL_PermutationTest_LSDvsPlacebo_Summary_%dcomp.csv', PRIMARY_NCOMP)), 'TextType', 'string');
        transfer_models = cellstr(P.Model(P.Dprime_perm_q < .05))';
        fprintf('Basel FDR-significant LSD models (%d comp): %d\n', PRIMARY_NCOMP, numel(transfer_models));
end
[found, sel_idx] = ismember(transfer_models, model_labels);
assert(all(found), 'Not found in model_labels: %s', strjoin(transfer_models(~found), ', '));
nM = numel(sel_idx);
assert(ismember(PRIMARY_NCOMP, ncomp_list) && ismember(PRIMARY_RESID, resid_modes) && ...
       ismember(PRIMARY_ZSCORE, zscore_modes), 'PRIMARY_* settings are not among the modes that are run');
is_main = @(T) T.NComp == PRIMARY_NCOMP & T.ResidMode == PRIMARY_RESID & T.ZscoreMode == PRIMARY_ZSCORE;

% Helpers 
z_rate = @(k, n) norminv((k + 0.5) ./ (n + 1));                                                   % log-linear corrected
p_fun  = @(null, obs, ctr) (sum(abs(null - ctr) >= abs(obs - ctr) - 1e-12) + 1) / (numel(null) + 1);  % two-sided
bh     = @(p) min(1, min((p(:)' * numel(p) ./ sum(p(:) <= p(:)', 1)) ./ (p(:)' >= p(:)), [], 2)); % BH q-values

%% =========================================================================
% 3. LOAD BASEL AVERAGED LSD MODELS + ORIGINAL WITHIN-BASEL d'
% =========================================================================
LSDm = cell(1, max(ncomp_list));
for nc = ncomp_list
    f = fullfile(basel_output_dir, sprintf('AveragedPLSModels_LSDvsPlacebo_%dcomp.mat', nc));
    assert(isfile(f), 'Missing: %s', f);
    LSDm{nc} = load(f, 'avg_BETA_final', 'avg_B_cov_all', 'avg_x_mean_all', 'avg_x_std_all', 'model_labels', 'max_ncomp');
    assert(LSDm{nc}.max_ncomp == nc, '%s was saved with %d components', f, LSDm{nc}.max_ncomp);
    assert(isequal(cellstr(LSDm{nc}.model_labels(:)), model_labels), 'Basel %dcomp model order differs from the edge-set file', nc);
end
fprintf('Loaded Basel LSD models for %s components | %d edge sets applied (%s)\n', mat2str(ncomp_list), nM, MODEL_SET);

BaselD = table();
for nc = ncomp_list
    f_final = fullfile(basel_output_dir, sprintf('BASEL_FinalTable_Dprime_Perm_p_Hit_FA_%dcomp.csv', nc));
    if ~isfile(f_final)
        f_final = fullfile(basel_output_dirPerm, sprintf('BASEL_FinalTable_Dprime_Perm_p_Hit_FA_%dcomp.csv', nc));
    end
    if isfile(f_final)
        T0 = readtable(f_final, 'TextType', 'string');
        Tk = table(T0.Model, repmat(nc, height(T0), 1), T0.Dprime, T0.p_perm, T0.q_FDR, T0.Hit_pct, T0.FalseAlarm_pct, ...
            'VariableNames', {'Model', 'NComp', 'Basel_Dprime', 'Basel_Dprime_p', 'Basel_Dprime_q', 'Basel_Hit_pct', 'Basel_FA_pct'});
        src = 'FinalTable (100-repeat d'', permutation p/q)';
    else
        T1 = readtable(fullfile(basel_output_dir, sprintf('BASEL_FinalSummary_LSDvsPlacebo_PerModel_MeanAcrossRepeats_%dcomp.csv', nc)), 'TextType', 'string');
        T2 = readtable(fullfile(basel_output_dirPerm, sprintf('BASEL_PermutationTest_LSDvsPlacebo_Summary_%dcomp.csv', nc)), 'TextType', 'string');
        [tf, loc] = ismember(T1.Model, T2.Model);  assert(all(tf), 'Basel CV and permutation tables list different models');
        Tk = table(T1.Model, repmat(nc, height(T1), 1), T1.Dprime_Mean, T2.Dprime_perm_p(loc), T2.Dprime_perm_q(loc), ...
            T1.LSD_Acc_Mean, 100 - T1.Placebo_Acc_Mean, ...
            'VariableNames', {'Model', 'NComp', 'Basel_Dprime', 'Basel_Dprime_p', 'Basel_Dprime_q', 'Basel_Hit_pct', 'Basel_FA_pct'});
        src = 'per-model CV summary + permutation summary';
    end
    BaselD = [BaselD; Tk]; %#ok<AGROW>
    fprintf('Basel within-dataset d'' (%d comp) from %s\n', nc, src);
end
assert(all(ismember(string(transfer_models), BaselD.Model)), 'Some transferred models are missing from the Basel results');

%% =========================================================================
% 4. APPLY TO FEP-HC
% =========================================================================
% Label permutations across participants (same for every model and variant)
rng(42);
perm_idx = zeros(nSub, n_perm);
for ip = 1:n_perm, perm_idx(:, ip) = randperm(nSub)'; end
perm_labels = label_vector(perm_idx);                                   % [subjects x n_perm]

covX = [ones(nSub, 1), covariates];
Xall = reshape(sfc_mat, [], nSub)';
Xr = cell(nM, 1);
for j = 1:nM
    e = all_net_edges{sel_idx(j)};
    Xr{j} = Xall(:, sub2ind(size(sfc_mat, [1 2]), e(:, 1), e(:, 2)));
end
clear Xall

metric_names = {'N_FEP', 'N_HC', 'FEP_LSDlike', 'HC_LSDlike', 'Hit_pct_FEP', 'FalseAlarm_pct_HC', ...
                'Dprime', 'Dprime_p', 'Criterion_c', ...
                'rho_Score_FD_FEP', 'rho_Score_FD_HC'};

summary = table();  per_subj = table();
for rm = 1:numel(resid_modes)
    resid_mode = resid_modes{rm};
    for nc = ncomp_list
        M = LSDm{nc};
        for zm = 1:numel(zscore_modes)
            zmode = zscore_modes{zm};
            v = nan(nM, numel(metric_names));
            for j = 1:nM
                inet = sel_idx(j);
                B = M.avg_B_cov_all{inet};  beta = M.avg_BETA_final{inet};  X = Xr{j};
                assert(numel(beta) == size(X, 2) + 1, '%s: weights/edges mismatch', model_labels{inet});

                % 1. Residualize
                switch resid_mode
                    case 'train',  R = X - covX * B;                  % Basel covariate betas (frozen)
                    case 'local',  R = X - covX * (covX \ X);         % FEP-HC's own betas
                end
                % 2. Z-score
                switch zmode
                    case 'train_zscore',  mu = M.avg_x_mean_all{inet};  sd = M.avg_x_std_all{inet};
                    case 'within_zscore', mu = mean(R, 1);              sd = std(R, 0, 1);   % labels not used
                end
                sd(sd == 0) = 1;
                % 3. Score: 1 = LSD-like
                s = [ones(nSub, 1), (R - mu) ./ sd] * beta;
                c = double(s >= 0.5);

                % 4. Observed metrics
                hits = sum(c == 1 & label_vector == 1);
                fas  = sum(c == 1 & label_vector == 0);
                zH = z_rate(hits, n1);  zF = z_rate(fas, n0);
                dp   = zH - zF;
                crit = -0.5 * (zH + zF);

                % 5. Permutation null for d' (labels shuffled across participants)
                null_dp = z_rate(sum(c == 1 & perm_labels == 1, 1), n1) - z_rate(sum(c == 1 & perm_labels == 0, 1), n0);

                % Motion: does the LSD score track FD within each group?
                rho_fep = corr(s(label_vector == 1), fd(label_vector == 1), 'Type', 'Spearman');
                rho_hc  = corr(s(label_vector == 0), fd(label_vector == 0), 'Type', 'Spearman');

                v(j, :) = [n1, n0, hits, fas, 100 * hits / n1, 100 * fas / n0, ...
                           dp, p_fun(null_dp, dp, 0), crit, ...
                           rho_fep, rho_hc];

                % Per-participant classifications
                cls = repmat("Placebo-like", nSub, 1);  cls(c == 1) = "LSD-like";
                per_subj = [per_subj; table(subj_str, group, repmat(string(transfer_models{j}), nSub, 1), ...
                    repmat(nc, nSub, 1), repmat(string(resid_mode), nSub, 1), repmat(string(zmode), nSub, 1), ...
                    fd, s, cls, 'VariableNames', {'SubjectID', 'Group', 'Model', 'NComp', 'ResidMode', ...
                    'ZscoreMode', 'MeanFD', 'Score', 'Classification'})]; %#ok<AGROW>
            end

            T = array2table(v, 'VariableNames', metric_names);
            T.Dprime_q = bh(T.Dprime_p);
            T = movevars(T, 'Dprime_q', 'After', 'Dprime_p');
            info = table(repmat("FEP-HC", nM, 1), string(transfer_models(:)), repmat(nc, nM, 1), ...
                         repmat(string(resid_mode), nM, 1), repmat(string(zmode), nM, 1), ...
                'VariableNames', {'Dataset', 'Model', 'NComp', 'ResidMode', 'ZscoreMode'});
            T = [info, T];
            summary = [summary; T]; %#ok<AGROW>

            main_tag = '';
            if nc == PRIMARY_NCOMP && strcmp(resid_mode, PRIMARY_RESID) && strcmp(zmode, PRIMARY_ZSCORE)
                main_tag = '   <<< MAIN ANALYSIS';
            end
            fprintf('\n=== Basel LSD models on FEP-HC | resid %s | %d comp | %s ===%s\n', resid_mode, nc, zmode, main_tag);
            fprintf('  two-sided d'' q < .05: %d of %d (%d FEP more LSD-like, %d less)\n', ...
                sum(T.Dprime_q < .05), nM, sum(T.Dprime_q < .05 & T.Dprime > 0), sum(T.Dprime_q < .05 & T.Dprime < 0));
            disp(T(:, {'Model', 'Hit_pct_FEP', 'FalseAlarm_pct_HC', 'Dprime', 'Criterion_c', 'Dprime_q', ...
                       'rho_Score_FD_FEP', 'rho_Score_FD_HC'}));
        end
    end
end

% Add each model's original within-Basel d' (row order kept)
[tf, loc] = ismember(strcat(summary.Model, "|", string(summary.NComp)), strcat(BaselD.Model, "|", string(BaselD.NComp)));
assert(all(tf), 'Basel context rows missing');
summary = [summary, BaselD(loc, {'Basel_Dprime', 'Basel_Dprime_p', 'Basel_Dprime_q', 'Basel_Hit_pct', 'Basel_FA_pct'})];
summary = movevars(summary, {'Basel_Dprime', 'Basel_Dprime_p', 'Basel_Dprime_q', 'Basel_Hit_pct', 'Basel_FA_pct'}, 'After', 'ZscoreMode');

% --- Save: MAIN and SUPPLEMENT ---
main_csv = fullfile(out_dir, 'Main', sprintf('LSDonFEP_%s_MAIN_%dcomp_resid-%s_%s.csv', ...
    MODEL_SET, PRIMARY_NCOMP, PRIMARY_RESID, PRIMARY_ZSCORE));
writetable(summary(is_main(summary), :), main_csv);
supp_csv = fullfile(out_dir, 'Supplement', sprintf('LSDonFEP_%s_AllModes_1-2-3comp.csv', MODEL_SET));
writetable(summary, supp_csv);
writetable(per_subj, fullfile(out_dir, 'Supplement', sprintf('LSDonFEP_%s_PerSubject_Classification_AllModes.csv', MODEL_SET)));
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
            W.(['Basel_Dprime' t])      = Tk.Basel_Dprime;
            W.(['Basel_Dprime_q' t])    = Tk.Basel_Dprime_q;
            W.(['Hit_pct_FEP' t])       = Tk.Hit_pct_FEP;
            W.(['FalseAlarm_pct_HC' t]) = Tk.FalseAlarm_pct_HC;
            W.(['Dprime' t])            = Tk.Dprime;
            W.(['Criterion_c' t])       = Tk.Criterion_c;
            W.(['Dprime_q' t])          = Tk.Dprime_q;
            fc = Tk.Model == "FullConnectome";
            if any(fc)
                fprintf('%d comp: full connectome d'' = %.2f, c = %.2f | mean |c| = %.2f | d'' q<.05: %d/%d\n', ...
                    nc, Tk.Dprime(fc), Tk.Criterion_c(fc), mean(abs(Tk.Criterion_c)), ...
                    sum(Tk.Dprime_q < .05), nM);
            end
        end
        writetable(W, fullfile(out_dir, 'Supplement', sprintf('LSDonFEP_%s_resid-%s_%s_CompareNcomp_%scomp.csv', ...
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
    fprintf('\n=== Median criterion c | LSD models on FEP-HC | %d comp ===\n', nc);
    fprintf('%-4s  %-7s %-14s %9s %10s %7s %15s\n', 'Rank', 'Resid', 'Z-score', 'Median c', 'Median |c|', 'IQR', 'Range');
    sub = sortrows(CritSummary(idx, :), 'Rank_abs_c');
    for k = 1:height(sub)
        fprintf('%-4d  %-7s %-14s %9.2f %10.2f %7.2f   [%5.2f, %5.2f]\n', sub.Rank_abs_c(k), ...
            sub.ResidMode(k), sub.ZscoreMode(k), sub.Median_c(k), sub.Median_abs_c(k), ...
            sub.IQR_c(k), sub.Min_c(k), sub.Max_c(k));
    end
end
writetable(CritSummary, fullfile(out_dir, 'Supplement', sprintf('LSDonFEP_%s_CriterionC_ByPipeline_%scomp.csv', MODEL_SET, ncomp_str)));

save(fullfile(out_dir, 'Supplement', sprintf('LSDonFEP_%s_AllResults.mat', MODEL_SET)), 'summary', 'per_subj', ...
    'CritSummary', 'ncomp_list', 'resid_modes', 'zscore_modes', 'n_perm', 'perm_idx', 'transfer_models', ...
    'MODEL_SET', 'PRIMARY_NCOMP', 'PRIMARY_RESID', 'PRIMARY_ZSCORE', '-v7.3');

%% =========================================================================
% MAIN ANALYSIS summary (for the main text)
% =========================================================================
Tm = summary(is_main(summary), :);
fprintf('\n################ MAIN ANALYSIS: Basel LSD models on FEP-HC | %d comp | resid %s | %s ################\n', ...
    PRIMARY_NCOMP, PRIMARY_RESID, PRIMARY_ZSCORE);
fprintf('FDR across %d, two-sided: d'' q < .05 in %d (%d FEP more LSD-like, %d less) | median c = %.2f\n', ...
    height(Tm), sum(Tm.Dprime_q < .05), sum(Tm.Dprime_q < .05 & Tm.Dprime > 0), sum(Tm.Dprime_q < .05 & Tm.Dprime < 0), ...
    median(Tm.Criterion_c));
disp(sortrows(Tm(:, {'Model', 'Basel_Dprime', 'Basel_Dprime_q', 'Hit_pct_FEP', 'FalseAlarm_pct_HC', 'Dprime', ...
                     'Criterion_c', 'Dprime_q'}), 'Dprime', 'descend'));
fprintf('\nDone. All results in: %s\n', out_dir);