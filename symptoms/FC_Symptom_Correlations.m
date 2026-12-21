%% FC_Symptom_Correlations.m
% Supplementary Table S8: Spearman correlations between network-interaction FC and symptom
% scores in FEP, plus a supplemental analysis excluding schizoaffective disorder.
%
%   1. Load FEP-HC connectivity, residualize for Age, Male, mean FD (fitted across FEP + HC),
%      and average FC within each of the 10 core network interactions
%   2. Match FEP participants to symptom scores and consensus diagnosis
%   3. MAIN (Table S8): 10 interactions x 5 symptom measures, all FEP, FDR across the 50 tests
%   4. SUPPLEMENTAL ANALYSIS: the 3 correlations that survive FDR in the main analysis
%      (YMRS with SAL.B-DN.C, DN.B-DN.C, FPN.C-DN.B), repeated without participants with
%      schizoaffective disorder. FDR across the 3 tests.
%
% Standalone; no local functions.

clear; clc;

%% ===================== 0. Settings =====================
base_dir     = '/Volumes/toshiba/LSD_November11';
fep_dir      = fullfile(base_dir, 'FEPModels', 'Output');
fep_tag      = 'FEP_DATASETS_combinedsubcorticalOnly_NO_GSR';
edge_file    = fullfile(base_dir, 'Within_Between_allEdge', 'Schaefer100_Tian38', 'edge_sets_and_labels.mat');
symptoms_csv = fullfile(base_dir, 'Symptoms', 'FULL_PsychoticSymptoms_IncludedParticipantsOnly_Cleaned.csv');
out_dir      = fullfile(base_dir, 'Figures', 'ViolinPlots_core10', 'FEP', '4_Symptoms_FC_Correlations');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% Same order as the columns of Table S8
symptom_vars = {'Total_PANSS', 'Positive_PANSS', 'Negative_PANSS', 'General_PANSS', 'YMRS_Total'};

% Same order as the rows of Table S8: {group, model name in the edge-set file, label}
targets = {
    'Default network C',         'Between-FPN C-DN C',   'FPN.C-DN.C'
    'Default network C',         'Between-DN C-TPar',    'DN.C-TPar'
    'Default network C',         'Between-SAL B-DN C',   'SAL.B-DN.C'
    'Default network C',         'Between-SMN A-DN C',   'SMN.A-DN.C'
    'Default network C',         'Between-DN B-DN C',    'DN.B-DN.C'
    'Frontoparietal network B',  'Between-SAL B-FPN B',  'SAL.B-FPN.B'
    'Frontoparietal network B',  'Between-LIM B-FPN B',  'LIM.B-FPN.B'
    'Frontoparietal network C',  'Between-FPN C-DN B',   'FPN.C-DN.B'
    'Frontoparietal network C',  'Between-LIM B-FPN C',  'LIM.B-FPN.C'
    'Salience B-amygdala',       'Between-SAL B-AMY',    'SAL.B-AMY'
};
target_group  = string(targets(:, 1));
target_models = string(targets(:, 2));
target_labels = string(targets(:, 3));
n_targets     = numel(target_models);

% Benjamini-Hochberg q-values
bh = @(p) min(1, min((p(:)' * numel(p) ./ sum(p(:) <= p(:)', 1)) ./ (p(:)' >= p(:)), [], 2));

%% ===================== 1. FC per interaction (residualized) =====================
E = load(edge_file, 'edge_sets', 'model_labels');
[found, target_idx] = ismember(target_models, string(E.model_labels(:)));
assert(all(found), 'Not in model_labels: %s', strjoin(target_models(~found), ', '));

load(fullfile(fep_dir, [fep_tag '_sfc_mat_FEP_vs_HC.mat']), 'sfc_mat');
load(fullfile(fep_dir, [fep_tag '_covariates_FEP_vs_HC.mat']), 'covariates');          % [Age, Male, Mean_FD]
load(fullfile(fep_dir, [fep_tag '_label_vector_FEP_vs_HC.mat']), 'label_vector');      % 1 = FEP, 0 = HC
load(fullfile(fep_dir, [fep_tag '_subject_id_vector_FEP_vs_HC.mat']), 'subject_id_vector');
n      = size(sfc_mat, 3);
is_fep = double(label_vector(:)) == 1;
ids    = "sub-" + string(subject_id_vector(:));
assert(numel(is_fep) == n && size(covariates, 1) == n && numel(ids) == n, 'Counts differ');
assert(size(covariates, 2) == 3 && ~any(isnan(covariates(:))), 'Covariates must be [Age, Male, Mean_FD] without NaNs');

cov_X    = [ones(n, 1), covariates];
sfc_flat = reshape(sfc_mat, [], n);
FC       = NaN(n, n_targets);
for k = 1:n_targets
    e = E.edge_sets{target_idx(k)};
    Y = sfc_flat(sub2ind(size(sfc_mat, [1 2]), e(:, 1), e(:, 2)), :)';      % participants x edges
    Y_resid  = Y - cov_X * (cov_X \ Y);
    FC(:, k) = mean(Y_resid, 2, 'omitnan');
end
fprintf('FC residualized for Age, Male, FD across %d participants (%d FEP, %d HC)\n', n, sum(is_fep), sum(~is_fep));

%% ===================== 2. Symptoms and diagnosis, matched to FEP =====================
S        = readtable(symptoms_csv);
fep_rows = find(is_fep);
sym_key  = regexprep(lower(strtrim(string(S.BIDS_ID))), '^sub-0*', 'sub-');   % 'sub-001' -> 'sub-1'
fep_key  = regexprep(lower(strtrim(ids(fep_rows))), '^sub-0*', 'sub-');
[~, i_sym, i_fep] = intersect(sym_key, fep_key, 'stable');
scores = S(i_sym, :);
FC_fep = FC(fep_rows(i_fep), :);
n_fep  = numel(i_fep);
fprintf('Matched %d / %d FEP participants with symptom data\n', n_fep, numel(fep_rows));
if n_fep < numel(fep_rows)
    warning('%d FEP participants have no row in the symptom CSV.', numel(fep_rows) - n_fep);
end

% Schizoaffective disorder: any spelling of the consensus diagnosis, including one misspelling in the file
col_names = string(scores.Properties.VariableNames);
dx_var = col_names(contains(lower(col_names), 'consensus') & contains(lower(col_names), 'diag'));
assert(~isempty(dx_var), 'No consensus diagnosis column. Columns: %s', strjoin(col_names, ', '));
dx     = lower(strtrim(string(scores.(dx_var(1)))));
dx     = replace(dx, "schizophoaffective", "schizoaffective");
has_dx = ~ismissing(dx) & dx ~= "";
is_sza = has_dx & contains(dx, "schizoaffective");
fprintf('Schizoaffective: %d | other diagnoses: %d | missing: %d\n', sum(is_sza), sum(has_dx & ~is_sza), sum(~has_dx));

%% ===================== 3. Main analysis: Table S8 =====================
n_meas = numel(symptom_vars);
nr     = n_targets * n_meas;
Interaction = strings(nr, 1);  Measure = strings(nr, 1);
[r_s, p] = deal(NaN(nr, 1));
row = 0;
for k = 1:n_targets
    for s = 1:n_meas
        row = row + 1;
        Interaction(row) = target_labels(k);  Measure(row) = symptom_vars{s};
        x  = FC_fep(:, k);  yv = double(scores.(symptom_vars{s}));
        ok = ~isnan(x) & ~isnan(yv);
        [r_s(row), p(row)] = corr(x(ok), yv(ok), 'Type', 'Spearman');
    end
end
pFDR = bh(p);                                % across all 50 tests
S8 = table(Interaction, Measure, r_s, p, pFDR);

% Same layout as Table S8: one row per interaction, r / p / pFDR for each measure
S8_wide = table(target_group, target_labels, 'VariableNames', {'Group', 'Interaction'});
for s = 1:n_meas
    in = S8.Measure == symptom_vars{s};      % rows are already in target order
    S8_wide.([symptom_vars{s} '_r'])    = S8.r_s(in);
    S8_wide.([symptom_vars{s} '_p'])    = S8.p(in);
    S8_wide.([symptom_vars{s} '_pFDR']) = S8.pFDR(in);
end

fprintf('\n=== TABLE S8: %d interactions x %d measures, FDR across %d tests ===\n', n_targets, n_meas, nr);
disp(S8_wide);
fprintf('Survive FDR (pFDR < .05):\n');
disp(S8(S8.pFDR < .05, :));
writetable(S8,      fullfile(out_dir, 'TableS8_FC_Symptom_Correlations_long.csv'));
writetable(S8_wide, fullfile(out_dir, 'TableS8_FC_Symptom_Correlations_wide.csv'));

fprintf('Saved Table S8 to %s\n', out_dir);

%% ===================== 4. SUPPLEMENTAL ANALYSIS: excluding schizoaffective disorder =====================
% Are the FDR-significant FC-YMRS correlations driven by participants with schizoaffective disorder?
% Uses the workspace from sections 0-3, so it can be run on its own after them.
supp_measure = 'YMRS_Total';
supp_labels  = ["SAL.B-DN.C"; "DN.B-DN.C"; "FPN.C-DN.B"];

[found, supp_idx] = ismember(supp_labels, target_labels);
assert(all(found), 'Label not found: %s', strjoin(supp_labels(~found), ', '));
keep     = has_dx & ~is_sza;                 % schizoaffective (and any missing diagnosis) excluded
yv       = double(scores.(supp_measure));
[r_s, p] = deal(NaN(numel(supp_idx), 1));
for k = 1:numel(supp_idx)
    x  = FC_fep(:, supp_idx(k));
    ok = keep & ~isnan(x) & ~isnan(yv);
    [r_s(k), p(k)] = corr(x(ok), yv(ok), 'Type', 'Spearman');
end
pFDR = bh(p);                                % across these 3 tests

Supp = table(supp_labels, r_s, p, pFDR, 'VariableNames', {'Interaction', 'r_s', 'p', 'pFDR'});
fprintf('\n=== SUPPLEMENTAL: FC vs YMRS, excluding schizoaffective disorder (n = %d) ===\n', sum(keep & ~isnan(yv)));
disp(Supp);
writetable(Supp, fullfile(out_dir, 'Supplemental_FC_YMRS_ExcludingSchizoaffective.csv'));