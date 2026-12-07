% Selection of the fixing bands with and without accounting for the choice
% of the threshold (Section 4.4 of the paper).
%
% For the four test cases and a budget eps = 0.5 %, it compares four rules
% for choosing the cut of each position on the calibration subset:
%   A  rule of the paper: the widest of the 52 candidate cuts whose one-sided
%      Clopper-Pearson bound (95 %) on the error rate is below the budget.
%   B  fixed-sequence testing (Learn then Test): the cuts are tested from the
%      strictest (0.999) towards the widest, stopping at the first failure.
%      It controls the error of the selected band without any multiplicity
%      correction.
%   C  rule A with a Bonferroni correction (alpha/52), as a reference.
%   D  rule B with the bound computed on an effective sample size that
%      accounts for the correlation of the errors within a day (Kish design
%      effect, estimated with the days as clusters).
%
% It solves no MILP and trains nothing: it loads the stored networks,
% reproduces the data split of define_NN.m (rng(0) + cvpartition) and
% evaluates the networks on the calibration subset and on the evaluation
% period. Two sanity checks are printed: the split must reproduce the stored
% test indices, and rule A must reproduce the stored bands. The coverage is
% computed over the days solved by the baseline and the error over the days
% that it closes, without the minimum-time filter, which never acts under
% these bands.
%
%     cd <repo>/reproduce ; fixed_sequence_check

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'matlab', 'common'));
c = uc_config();
R = c.matlabRoot;

% case | folder | stored bands | training labels | baseline 2021-23 | epgap | hydro
C = { 'Thermal, simplified',      'thermal_base',          'data/Fixing_bands_eps005.mat', 'data/Training_Data_2019-2021.mat',  'results/MIP_Baseline_thermal_2021-2023.mat', 0.001, false
      'Thermal, extended',        'thermal_extended',      'data/Fixing_bands.mat',        'data/Training_Data_2019-2021.mat',  'results/MIP_Baseline_2021-2023_i9.mat',      0.001, false
      'Hydrothermal, simplified', 'hydrothermal_base',     'data/Fixing_bands_S2.mat',     'data/Training_Data.mat',            'results/MIP_Baseline_2021-2023.mat',         0.015, true
      'Hydrothermal, extended',   'hydrothermal_extended', 'data/Fixing_bands.mat',        'results/MIP_Results_2019-2021.mat', 'results/MIP_Baseline_2021-2023.mat',         0.015, true };

epsB   = 0.005;
alpha  = 0.05;
candHi = [0.50:0.01:0.99, 0.995, 0.999];
rules  = {'A','B','C','D'};

for k = 1:size(C,1)
    d = fullfile(R, C{k,2});
    hydro = C{k,7};
    fprintf('\n================ %s ================\n', C{k,1});

    % ---- labels of the training period, exactly as in define_NN.m ----
    rng(0);
    S = load(fullfile(d, strrep(C{k,4}, '/', filesep)));
    if isfield(S, 'OK') && strcmp(C{k,2}, 'hydrothermal_extended')
        keep = S.OK(:) > 0;
    else
        keep = true(size(S.ND,1),1);
    end
    ND = S.ND(keep,:);
    if hydro
        U = cat(2, S.U(keep,:,:), S.Ug(keep,:,:), S.Up(keep,:,:));
        idGroups = {[1 2],[3 4],[7 8],[9 10],[11 12 13],[15 16], 17:22, 23:28};
        idxTurb = 17:22; idxPump = 23:28;
    else
        U = S.U(keep,:,:);
        idGroups = {[1 2],[3 4],[7 8],[9 10],[11 12 13],[15 16]};
        idxTurb = []; idxPump = [];
    end
    numGen = size(U,2);
    U = permute(canonicalize(permute(double(U),[3 2 1]), idGroups), [3 2 1]);   % [n x G x 24]
    numSamples = size(ND,1);
    cv1 = cvpartition(numSamples, 'HoldOut', 0.40);
    idxHold  = find(test(cv1));
    cv2 = cvpartition(numel(idxHold), 'HoldOut', 0.75);
    idxRest  = idxHold(test(cv2));
    cv3 = cvpartition(numel(idxRest), 'HoldOut', 0.5);
    idxCal  = idxRest(training(cv3));
    idxTest = idxRest(test(cv3));

    B = load(fullfile(d, strrep(C{k,3}, '/', filesep)));
    okSplit = isequal(idxTest(:), double(B.idxTest(:)));
    fprintf('Split reproduced (same test indices as stored): %d | calibration days: %d\n', okSplit, numel(idxCal));

    % ---- network probabilities on the calibration subset ----
    N = load(fullfile(d, 'trained models', 'NN.mat'), 'netTrained');
    net = N.netTrained;
    nCal = numel(idxCal);
    Pcal = zeros(24, numGen, nCal);
    for i = 1:nCal, Pcal(:,:,i) = netProb(net, ND(idxCal(i),:)', numGen); end
    Ycal = permute(U(idxCal,:,:), [3 2 1]);                                % [24 x G x n]

    % ---- OFF budgets: positions of the reversible units only ----
    epsOFF = zeros(1,numGen); epsOFF([idxTurb idxPump]) = epsB;
    epsON  = epsB*ones(1,numGen);

    bands = struct();
    for r = 1:numel(rules)
        [hi, lo] = calibrate(Pcal, Ycal, epsON, epsOFF, alpha, candHi, rules{r});
        if strcmp(C{k,2}, 'hydrothermal_extended'), hi(16) = NaN; end    % manual override of the paper (unit 16)
        bands.(rules{r}).hi = hi;  bands.(rules{r}).lo = lo;
    end
    savedHi = B.hiBand(:)'; savedLo = B.loBand(:)';
    fprintf('Rule A reproduces the stored bands: ON %d, OFF %d\n', ...
        isequaln(round(bands.A.hi,4), round(savedHi,4)), isequaln(round(bands.A.lo,4), round(savedLo,4)));

    % ---- evaluation period ----
    E = load(fullfile(d, strrep(C{k,5}, '/', filesep)));
    if hydro, Ue = cat(2, E.U, E.Ug, E.Up); else, Ue = E.U; end
    Ue = permute(canonicalize(permute(double(Ue),[3 2 1]), idGroups), [3 2 1]);
    nE = size(E.ND,1);
    Pev = zeros(24, numGen, nE);
    for i = 1:nE, Pev(:,:,i) = netProb(net, E.ND(i,:)', numGen); end
    Yev = permute(Ue, [3 2 1]);
    closed = E.OK(:) > 0 & isfinite(E.Z(:)) & E.OPT_GAP(:) <= C{k,6}*1.001;
    valid  = isfinite(E.Z(:)) & E.Z(:) > 0;
    fprintf('Evaluation days solved %d, closed by the baseline %d\n', nnz(valid), nnz(closed));

    fprintf('%-4s %7s %10s %10s %10s   positions whose band differs from rule A (cut A -> cut of the rule)\n', ...
        'Rule', 'bands', 'cover %', 'err %', 'cal err %');
    for r = 1:numel(rules)
        hi = bands.(rules{r}).hi;  lo = bands.(rules{r}).lo;
        [FON, FOFF] = applyBands(Pev, hi, lo, idGroups, idxTurb, idxPump);
        cover = (nnz(FON(:,:,valid)) + nnz(FOFF(:,:,valid))) / (24*numGen*nnz(valid));
        Yc = Yev(:,:,closed); Fc1 = FON(:,:,closed); Fc0 = FOFF(:,:,closed);
        err = (nnz(Yc(Fc1)==0) + nnz(Yc(Fc0)==1)) / max(1, nnz(Fc1)+nnz(Fc0));
        [CON, COFF] = applyBands(Pcal, hi, lo, idGroups, idxTurb, idxPump);
        errCal = (nnz(Ycal(CON)==0) + nnz(Ycal(COFF)==1)) / max(1, nnz(CON)+nnz(COFF));
        dif = '';
        for g = 1:numGen
            if ~isequaln(hi(g), bands.A.hi(g)), dif = [dif sprintf(' %s-ON %s->%s', pname(g,numGen), num2s(bands.A.hi(g)), num2s(hi(g)))]; end %#ok<AGROW>
            if ~isequaln(lo(g), bands.A.lo(g)), dif = [dif sprintf(' %s-OFF %s->%s', pname(g,numGen), num2s(bands.A.lo(g)), num2s(lo(g)))]; end %#ok<AGROW>
        end
        nb = nnz(~isnan(hi)) + nnz(~isnan(lo));
        fprintf('%-4s %7d %10.2f %10.3f %10.3f  %s\n', rules{r}, nb, 100*cover, 100*err, 100*errCal, dif);
    end
end

% =========================================================================
function P = netProb(net, x, numGen)
% Probabilities [24 x G] of one day. Some installations require predict to
% receive a formatted dlarray; the plain call is tried first.
persistent useDl
if isempty(useDl), useDl = false; end
if ~useDl
    try
        P = predict(net, x);
    catch
        useDl = true;
    end
end
if useDl
    P = extractdata(predict(net, dlarray(single(x), 'TC')));
end
P = double(P);
if size(P,1) ~= 24 && size(P,2) == 24, P = P'; end
assert(isequal(size(P), [24 numGen]), 'Unexpected size of the network output');
end

function [hi, lo] = calibrate(P, Y, epsON, epsOFF, alpha, cand, rule)
G = size(P,2);
hi = nan(1,G); lo = nan(1,G);
a = alpha; if strcmp(rule,'C'), a = alpha/numel(cand); end
cutsOn  = cand;                      % ascending: from the widest to the strictest
cutsOff = sort(1-cand, 'descend');   % from the widest to the strictest
for g = 1:G
    p = squeeze(P(:,g,:));  y = squeeze(Y(:,g,:));     % [24 x n]
    if epsON(g) > 0
        pass = arrayfun(@(h) ok(p > h, y == 0, epsON(g), a, rule), cutsOn);
        hi(g) = pick(cutsOn, pass, rule);
    end
    if epsOFF(g) > 0
        pass = arrayfun(@(h) ok(p < h, y == 1, epsOFF(g), a, rule), cutsOff);
        lo(g) = pick(cutsOff, pass, rule);
    end
end
end

function c = pick(cuts, pass, rule)
% cuts ordered from the widest to the strictest.
c = NaN;
switch rule
    case {'A','C'}                    % the widest cut that passes
        i = find(pass, 1, 'first');
        if ~isempty(i), c = cuts(i); end
    case {'B','D'}                    % fixed sequence from the strictest cut
        for i = numel(cuts):-1:1
            if pass(i), c = cuts(i); else, break; end
        end
end
end

function t = ok(sel, wrong, epsg, a, rule)
n = nnz(sel);  k = nnz(wrong & sel);
if strcmp(rule, 'D') && n > 0 && k > 0
    nd = sum(sel, 1);  kd = sum(wrong & sel, 1);      % per day
    D = nnz(nd);  ph = k/n;
    Vc = D/(D-1) * sum((kd - ph*nd).^2) / n^2;       % cluster (between-day) variance
    Vb = ph*(1-ph)/n;                                % binomial variance
    deff = max(1, Vc/Vb);
    n = n/deff;  k = k/deff;
end
t = cpUB(k, n, a) <= epsg;
end

function u = cpUB(k, n, a)
if n == 0 || k >= n, u = 1; else, u = betainv(1-a, k+1, n-k); end
end

function [FON, FOFF] = applyBands(P, hi, lo, groups, grpT, grpP)
% As applyBands in calibrate_fixing.m: stacked encoding, contradictions
% released and at most six turbine and pump positions fixed per hour.
FON  = P > reshape(hi,1,[]);
FOFF = P < reshape(lo,1,[]);
for k = 1:numel(groups)
    idx = groups{k};
    for j = 2:numel(idx)
        FON(:,idx(1:j-1),:)  = FON(:,idx(1:j-1),:)  | FON(:,idx(j),:);
        FOFF(:,idx(j:end),:) = FOFF(:,idx(j:end),:) | FOFF(:,idx(j-1),:);
    end
end
cf = FON & FOFF;  FON(cf) = false;  FOFF(cf) = false;
if isempty(grpT), return; end
tot = sum(FON(:,grpT,:),2) + sum(FON(:,grpP,:),2);
[tI,~,sI] = ind2sub(size(tot), find(tot > numel(grpT)));
for m = 1:numel(tI)
    t = tI(m); s = sI(m);
    nT = sum(FON(t,grpT,s)); nP = sum(FON(t,grpP,s));
    while nT + nP > numel(grpT)
        if nP == 0 || (nT > 0 && P(t,grpT(nT),s) <= P(t,grpP(nP),s))
            FON(t,grpT(nT),s) = false; nT = nT - 1;
        else
            FON(t,grpP(nP),s) = false; nP = nP - 1;
        end
    end
end
end

function X = canonicalize(X, groups)
for k = 1:numel(groups)
    idx = groups{k};
    cnt = sum(X(:,idx,:), 2);
    for j = 1:numel(idx), X(:,idx(j),:) = cnt >= j; end
end
end

function s = pname(g, G)
if G == 28 && g > 16
    if g <= 22, s = sprintf('T%d', g-16); else, s = sprintf('P%d', g-22); end
else
    s = sprintf('%d', g);
end
end

function s = num2s(x)
if isnan(x), s = '--'; else, s = sprintf('%.3g', x); end
end
