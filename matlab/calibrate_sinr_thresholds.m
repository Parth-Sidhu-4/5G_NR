function calibrate_sinr_thresholds(varargin)
%CALIBRATE_SINR_THRESHOLDS  Link-level SINR thresholds for CQI 1..15 and MCS 0..28 (5G NR PDSCH, MCS Table 1).
%
%   calibrate_sinr_thresholds                    % full run, 4-PRB reference allocation
%   calibrate_sinr_thresholds('Quick',true)      % fast sanity run (coarser, noisier) -- do this FIRST
%   calibrate_sinr_thresholds('RefNPRB',13)      % other reference allocation size
%   calibrate_sinr_thresholds('UseParallel',true)% needs Parallel Computing Toolbox
%
% WHAT IT COMPUTES
%   For every (modulation, target code rate) pair -- the 29 MCS of TS 38.214 Table 5.1.3.1-1 and the 15 CQI entries of
%   Table 5.2.2.1-2 -- the SINR (per resource element, dB) at which the first-transmission BLER of a real PDSCH receiver
%   equals BlerTarget (default 10 %). The receiver is: DM-RS-based channel estimation (nrChannelEstimate), MMSE
%   equalisation, soft demapping, LDPC decoding (nrDLSCHDecoder). Channel: AWGN (static), because the project's
%   simulator already supplies the *instantaneous per-PRB SINR including fast fading and interference*, and maps it to
%   BLER per grant; the matching link abstraction is "BLER vs instantaneous SINR".
%
% CONFIGURATION (must match the project, nr_rrm/config.py; verified by the self-checks below)
%   30 kHz SCS, 51 PRB carrier, 1 layer (SISO), PDSCH mapping type A, symbols S=2..13 (L=12),
%   DM-RS type 1, type-A position 2, additional position 1 (-> DM-RS symbols 2 and 11), 1 CDM group without data
%   -> 12 DM-RS RE/PRB, 132 data RE/PRB, xOverhead = 0, MCS Table 1 (64QAM), no transform precoding.
%
% OUTPUT (written next to this file unless OutFile is absolute)
%   sinr_thresholds.csv  -> copy to  <project>/data/sinr_thresholds.csv   (schema: kind,index,sinr_db)
%   sinr_thresholds_raw.csv, bler_points.csv, bler_curves.png, thresholds.mat
%
% DEFINITION OF SINR: per-RE ratio of average received signal power (data and DM-RS REs have equal power, no boost)
% to the noise(+interference treated as Gaussian) variance per RE. Identical to the project's per-PRB SINR definition.
%
% NOT INCLUDED (deliberate): fading. See the notes printed at the end.

p = inputParser;
addParameter(p,'RefNPRB',4);                         % reference grant size (project's provisional file used 4)
addParameter(p,'BlerTarget',0.1);
addParameter(p,'MinErrors',100);                     % stop a point after this many block errors ...
addParameter(p,'MaxBlocks',20000);                   % ... or this many blocks
addParameter(p,'SnrStepDb',0.25);
addParameter(p,'Decoder','Layered belief propagation'); % [A] receiver choice; also: 'Normalized min-sum','Offset min-sum','Belief propagation'
addParameter(p,'MaxLDPCIter',25);                    % [A]
addParameter(p,'PerfectCE',false);                   % true = ideal channel knowledge (sensitivity only)
addParameter(p,'OutFile','sinr_thresholds.csv');
addParameter(p,'Seed',2024);
addParameter(p,'UseParallel',false);
addParameter(p,'Quick',false);
parse(p,varargin{:});
o = p.Results;
if o.Quick
    o.MinErrors = 20; o.MaxBlocks = 400; o.SnrStepDb = 0.5; o.Decoder = 'Normalized min-sum'; o.MaxLDPCIter = 10; % Quick is NOT representative
end
here = fileparts(mfilename('fullpath'));
if ~(ischar(o.OutFile) && (startsWith(o.OutFile,'/') || contains(o.OutFile,':'))), o.OutFile = fullfile(here,o.OutFile); end

% ---------------------------------------------------------------- tables (copied from nr_rrm/nr_tables.py, which was
% cross-checked against an independent 3GPP text mirror and Sionna; columns: Qm, R x 1024)
MCS = [ 2 120; 2 157; 2 193; 2 251; 2 308; 2 379; 2 449; 2 526; 2 602; 2 679; 4 340; 4 378; 4 434; 4 490; 4 553; ...
        4 616; 4 658; 6 438; 6 466; 6 517; 6 567; 6 616; 6 666; 6 719; 6 772; 6 822; 6 873; 6 910; 6 948 ];
CQI = [ 2 78; 2 120; 2 193; 2 308; 2 449; 2 602; 4 378; 4 490; 4 616; 6 466; 6 567; 6 666; 6 772; 6 873; 6 948 ];
% Expected TBS from the Python project (exact TS 38.214 5.1.3.2 procedure), per MCS, for 4 / 13 / 51 PRB
EXPECTED.n4  = [120 160 192 256 320 384 456 552 640 704 704 808 888 1032 1160 1288 1352 1352 1480 1608 1800 1928 2088 2216 2408 2536 2728 2792 2976];
EXPECTED.n13 = [408 528 640 848 1032 1288 1544 1800 2024 2280 2280 2536 2976 3368 3752 4096 4352 4352 4608 5120 5632 6144 6656 7168 7680 8192 8712 9224 9480];
EXPECTED.n51 = [1608 2088 2536 3368 4032 4992 5888 6912 7936 8968 8968 9992 11272 12808 14600 16136 17424 17424 18432 20496 22536 24072 26120 28168 30216 32264 34816 35856 36896];
modName = containers.Map({2,4,6},{'QPSK','16QAM','64QAM'});

% ---------------------------------------------------------------- carrier / PDSCH template + SELF-CHECKS
carrier = nrCarrierConfig; carrier.SubcarrierSpacing = 30; carrier.NSizeGrid = 51; carrier.NStartGrid = 0;
carrier.CyclicPrefix = 'normal';
assert(carrier.SlotsPerFrame == 20, 'unexpected slots per frame for 30 kHz');
for nprb = [4 13 51]
    pd = makePdsch(nprb,'QPSK');
    ind = nrPDSCHIndices(carrier,pd); dm = nrPDSCHDMRSIndices(carrier,pd);
    assert(numel(dm)/nprb == 12,  'DM-RS RE/PRB = %g, project assumes 12', numel(dm)/nprb);
    assert(numel(ind)/nprb == 132,'PDSCH data RE/PRB = %g, project assumes 132', numel(ind)/nprb);
    exp = EXPECTED.(sprintf('n%d',nprb));
    for m = 0:28
        t = nrTBS(modName(MCS(m+1,1)),1,nprb,132,MCS(m+1,2)/1024,0);
        assert(t == exp(m+1), 'TBS mismatch: PRB=%d MCS=%d MATLAB=%d project=%d', nprb, m, t, exp(m+1));
    end
end
fprintf('Self-checks passed: 132 data RE/PRB, 12 DM-RS RE/PRB, nrTBS == project TBS for all 29 MCS at 4/13/51 PRB.\n');

% ---------------------------------------------------------------- cases
cases = [MCS, (0:28).', zeros(29,1); CQI, (1:15).', ones(15,1)];     % Qm, R1024, index, isCQI
nC = size(cases,1);
res = cell(nC,1);
pf = 0; if o.UseParallel, pf = Inf; end
fprintf('Running %d cases at %d PRB (target BLER %.3g)...\n', nC, o.RefNPRB, o.BlerTarget);
t0 = tic;
parfor (ic = 1:nC, pf)
    tc = tic;
    res{ic} = findThreshold(cases(ic,1), cases(ic,2), o, carrier, modName, o.Seed + ic);
    fprintf('[%2d/%d] %s index %2d (Qm=%d, R=%4d): threshold %7.3f dB   (%.0f s, %d SNR points)\n', ic, nC, ...
        ternary(cases(ic,4)==1,'CQI','MCS'), cases(ic,3), cases(ic,1), cases(ic,2), res{ic}.thr, toc(tc), height(res{ic}.points));
end
fprintf('Done in %.1f min.\n', toc(t0)/60);

thr = cellfun(@(r) r.thr, res); tbs = cellfun(@(r) r.tbs, res); sh = cellfun(@(r) r.shannon, res);
isC = cases(:,4) == 1;
rawMcs = thr(~isC); rawCqi = thr(isC);
mcsT = cummax(rawMcs); cqiT = cummax(rawCqi);        % loader requires non-decreasing; see notes
nViolM = sum(diff(rawMcs) < -1e-9); nViolC = sum(diff(rawCqi) < -1e-9);

% ---------------------------------------------------------------- write files
fid = fopen(o.OutFile,'w');
if o.Quick, st = 'PROVISIONAL_QUICK_RUN_NOT_FOR_USE'; else, st = 'CALIBRATED_LINK_LEVEL_MATLAB_5G_TOOLBOX_AWGN'; end
fprintf(fid,'# STATUS: %s\n', st);
fprintf(fid,'# Generated %s by matlab/calibrate_sinr_thresholds.m, MATLAB %s.\n', datestr(now,'yyyy-mm-dd HH:MM'), version);
fprintf(fid,'# AWGN, DM-RS channel estimation (PerfectCE=%d), MMSE, %s LDPC (%d it), BLER target %.3g, ref allocation %d PRB,\n', o.PerfectCE, o.Decoder, o.MaxLDPCIter, o.BlerTarget, o.RefNPRB);
fprintf(fid,'# MinErrors %d, MaxBlocks %d, step %.2f dB. Thresholds made non-decreasing with cummax (raw in sinr_thresholds_raw.csv).\n', o.MinErrors, o.MaxBlocks, o.SnrStepDb);
fprintf(fid,'kind,index,sinr_db\n');
for i = 1:15, fprintf(fid,'CQI,%d,%.4f\n', i, cqiT(i)); end
for i = 0:28, fprintf(fid,'MCS,%d,%.4f\n', i, mcsT(i+1)); end
fclose(fid);
T = table(cases(:,4),cases(:,3),cases(:,1),cases(:,2),tbs,thr,sh,thr-sh, 'VariableNames', ...
    {'isCQI','index','Qm','R1024','TBS','sinr_db_raw','shannon_bound_db','gap_to_shannon_db'});
writetable(T, strrep(o.OutFile,'.csv','_raw.csv'));
P = table(); for ic = 1:nC
    pt = res{ic}.points; pt.isCQI = repmat(cases(ic,4),height(pt),1); pt.index = repmat(cases(ic,3),height(pt),1); P = [P; pt]; end %#ok<AGROW>
writetable(P, fullfile(fileparts(o.OutFile),'bler_points.csv'));
save(fullfile(fileparts(o.OutFile),'thresholds.mat'),'T','o','mcsT','cqiT','rawMcs','rawCqi');
try
    f = figure('Visible','off'); hold on;
    for m = [0 5 10 15 20 25 28]
        pt = res{m+1}.points; semilogy(pt.snr_db, max(pt.bler,1e-4),'-o','DisplayName',sprintf('MCS %d',m),'MarkerSize',3);
    end
    yline(o.BlerTarget,'k--','HandleVisibility','off'); set(gca,'YScale','log'); grid on; legend('Location','southwest');
    xlabel('SINR per RE (dB)'); ylabel('BLER'); title(sprintf('PDSCH BLER, AWGN, %d PRB',o.RefNPRB));
    saveas(f, fullfile(fileparts(o.OutFile),'bler_curves.png')); close(f);
catch, end

% ---------------------------------------------------------------- report
shM = sh(~isC);
fprintf('\n idx   MCS thr(dB)  gap-to-Shannon(dB)      CQI thr(dB)\n');
for i = 0:28
    s = ''; if i <= 14, s = sprintf('CQI%-2d %8.3f', i+1, cqiT(i+1)); end
    fprintf(' %3d  %9.3f  %10.3f           %s\n', i, mcsT(i+1), rawMcs(i+1) - shM(i+1), s);
end
fprintf('\nraw non-monotone steps: MCS %d, CQI %d (fixed by cummax)\n', nViolM, nViolC);
fprintf('Wrote %s\n', o.OutFile);
fprintf(['Copy it to <project>/data/sinr_thresholds.csv (replace the existing file).\n' ...
 'NOTES: (1) AWGN thresholds are the right abstraction for a simulator that already provides instantaneous per-PRB SINR with\n' ...
 'fading; fading is NOT re-applied here. (2) Thresholds depend on grant size (TB length): rerun with RefNPRB=13 or 51 to see the\n' ...
 'spread. (3) Decoder algorithm/iterations and channel estimator are receiver choices; state them in your report.\n']);
end

% =================================================================================================================
function pd = makePdsch(nprb, mod)
pd = nrPDSCHConfig;
pd.PRBSet = 0:nprb-1; pd.SymbolAllocation = [2 12]; pd.MappingType = 'A'; pd.NumLayers = 1; pd.Modulation = mod;
pd.RNTI = 1; pd.VRBToPRBInterleaving = false;
pd.DMRS.DMRSConfigurationType = 1; pd.DMRS.DMRSTypeAPosition = 2; pd.DMRS.DMRSAdditionalPosition = 1;
pd.DMRS.DMRSLength = 1; pd.DMRS.NumCDMGroupsWithoutData = 1; pd.DMRS.DMRSPortSet = 0;
pd.EnablePTRS = false; pd.ReservedPRB = {};
end

function out = findThreshold(qm, r1024, o, carrier, modName, seed)
nprb = o.RefNPRB; mod = modName(qm); r = r1024/1024;
pd = makePdsch(nprb, mod);
[ind, info] = nrPDSCHIndices(carrier, pd);
dmInd = nrPDSCHDMRSIndices(carrier, pd);
tbs = nrTBS(mod, 1, nprb, 132, r, 0);
nre = numel(ind);
shannon = 10*log10(2^(tbs/nre) - 1);               % hard lower bound on required SNR (capacity of a unit-power complex AWGN RE)
% DM-RS symbols for each of the 20 slots of a frame
dmSym = cell(carrier.SlotsPerFrame,1);
for s = 1:carrier.SlotsPerFrame, c = carrier; c.NSlot = s-1; dmSym{s} = nrPDSCHDMRS(c, pd); end
rs = RandStream('Threefry','Seed',seed);
enc = nrDLSCH('MultipleHARQProcesses',false,'TargetCodeRate',r);
dec = nrDLSCHDecoder('MultipleHARQProcesses',false,'TargetCodeRate',r,'TransportBlockLength',tbs, ...
    'LDPCDecodingAlgorithm',o.Decoder,'MaximumLDPCIterationCount',o.MaxLDPCIter);
ctx = struct('qm',qm,'mod',mod,'pd',pd,'ind',ind,'info',info,'dmInd',dmInd,'dmSym',{dmSym},'enc',enc,'dec',dec,'rs',rs,'n0',0);
pts = table('Size',[0 4],'VariableTypes',{'double','double','double','double'},'VariableNames',{'snr_db','bler','nerr','nblk'});
coarse = 1.0; snr = shannon - 1; lo = []; hi = [];
% (1) coarse upward search (1 dB) until BLER <= target
while snr <= 45
    [b, ne, nb] = simPoint(snr, ctx, carrier, o); pts = [pts; {snr, b, ne, nb}]; %#ok<AGROW>
    fprintf('      snr %7.2f dB  BLER %.4f  (%d err / %d blk)\n', snr, b, ne, nb);
    if b <= o.BlerTarget
        if isempty(lo), error('BLER target already met at the Shannon bound -- configuration error (qm=%d, R=%d)', qm, r1024); end
        hi = struct('snr',snr,'b',b,'nb',nb); break;
    end
    lo = struct('snr',snr,'b',b,'nb',nb); snr = snr + coarse;
end
if isempty(hi), error('Target BLER never reached up to 45 dB (qm=%d, R=%d)', qm, r1024); end
% (2) bisection until the bracket is no wider than SnrStepDb
while hi.snr - lo.snr > o.SnrStepDb + 1e-9
    mid = (lo.snr + hi.snr)/2;
    [b, ne, nb] = simPoint(mid, ctx, carrier, o); pts = [pts; {mid, b, ne, nb}]; %#ok<AGROW>
    fprintf('      snr %7.2f dB  BLER %.4f  (%d err / %d blk)\n', mid, b, ne, nb);
    if b > o.BlerTarget, lo = struct('snr',mid,'b',b,'nb',nb); else, hi = struct('snr',mid,'b',b,'nb',nb); end
end
% (3) log-linear interpolation of BLER between the bracket ends
b1 = max(lo.b, 0.5/lo.nb); b2 = max(hi.b, 0.5/hi.nb);
w = (log10(o.BlerTarget) - log10(b1)) / (log10(b2) - log10(b1));
thr = lo.snr + w*(hi.snr - lo.snr);
assert(thr >= shannon, 'threshold below Shannon bound: SNR scaling error');
pts = sortrows(pts,'snr_db');
out = struct('thr', thr, 'tbs', tbs, 'shannon', shannon, 'points', pts);
end

function [bler, nerr, nblk] = simPoint(snr, ctx, carrier, o)
n0 = 10^(-snr/10); nerr = 0; nblk = 0; qm = ctx.qm; mod = ctx.mod; pd = ctx.pd; ind = ctx.ind; dmInd = ctx.dmInd;
tbsLen = ctx.dec.TransportBlockLength;
while nerr < o.MinErrors && nblk < o.MaxBlocks
    nblk = nblk + 1;
    c = carrier; c.NSlot = mod2(nblk-1, carrier.SlotsPerFrame);
    trb = randi(ctx.rs,[0 1],tbsLen,1); setTransportBlock(ctx.enc, int8(trb));
    cw = ctx.enc(mod, 1, ctx.info.G, 0);
    sym = nrPDSCH(c, pd, cw);
    g = nrResourceGrid(c, 1);
    g(ind) = sym; g(dmInd) = ctx.dmSym{c.NSlot+1};
    rx = g + sqrt(n0/2)*complex(randn(ctx.rs,size(g)), randn(ctx.rs,size(g)));
    if o.PerfectCE
        H = ones(size(rx)); nv = n0;
    else
        [H, nv] = nrChannelEstimate(c, rx, dmInd, ctx.dmSym{c.NSlot+1}, 'CDMLengths', pd.DMRS.CDMLengths);
    end
    [pr, ph] = nrExtractResources(ind, rx, H);
    [eq, csi] = nrEqualizeMMSE(pr, ph, nv);
    llr = nrPDSCHDecode(c, pd, eq, nv);
    if iscell(llr), llr = llr{1}; end
    llr = llr(:) .* repelem(csi(:), qm);
    try, resetSoftBuffer(ctx.dec, 0); catch, try, resetSoftBuffer(ctx.dec); catch, end, end
    [~, blkerr] = ctx.dec(llr, mod, 1, 0);
    nerr = nerr + double(blkerr);
end
bler = nerr/nblk;
end

function y = ternary(c, a, b), if c, y = a; else, y = b; end, end

function r = mod2(a, b), r = a - b*floor(a/b); end
