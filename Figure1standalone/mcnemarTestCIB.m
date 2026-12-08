function S = mcnemarTestCIB(tblC, tblI, tblB)
% MCNEMARTESTCIB  Run full McNemar analysis for Contra, Ipsi, Bilateral.
%
%   S = mcnemarTestCIB(tblC, tblI, tblB)
%
%   Each input must be a 2x2 contingency table:
%       [ a  b
%         c  d ]
%
%   Returns a struct with fields .Contra, .Ipsi, .Bilat
%   Each contains: a,b,c,d, nDiscordant, chi2_cc, p_chi, p_exact,
%   Delta, Delta_CI (1x2), OR, OR_CI (1x2)

    S.Contra = analyzeOne(tblC);
    S.Ipsi   = analyzeOne(tblI);
    S.Bilat  = analyzeOne(tblB);
end

%% ------------------------------------------------------------------------
function out = analyzeOne(tbl)
% Safety check
if ~isequal(size(tbl), [2 2])
    error('Input must be a 2×2 table: [a b; c d].');
end

a = tbl(1,1);
b = tbl(1,2);   % recruited
c = tbl(2,1);   % silenced
d = tbl(2,2);

n = b + c;

%--- continuity-corrected McNemar chi-square
if n == 0
    chi2_cc = 0;
    p_chi = 1;
else
    chi2_cc = (abs(b - c) - 1)^2 / n;
    p_chi = 1 - chi2cdf(chi2_cc, 1);
end

%--- exact McNemar test (two-sided, binomial)
if n == 0
    p_exact = 1;
else
    k = min(b, c);
    p_exact = 2 * binocdf(k, n, 0.5);
    p_exact = min(p_exact, 1);
end

%--- Effect size Delta = (b - c)/(b + c) and CI via binomial on p=b/n
if n == 0
    Delta = NaN;
    Delta_CI = [NaN NaN];
else
    phat = b / n;
    [~, CIphat] = binofit(b, n, 0.05);  % <-- FIX: capture CI
    Delta = 2*phat - 1;
    Delta_CI = 2*CIphat - 1;            % 1x2 interval [low high]
end

%--- Odds ratio with 0.5 Haldane-Anscombe correction
b2 = b + 0.5;
c2 = c + 0.5;
OR = b2 / c2;
z = 1.96;
se = sqrt(1/b2 + 1/c2);
logOR_CI = log(OR) + z * [-1 1] * se;
OR_CI = exp(logOR_CI);

%--- Pack output
out = struct();
out.a = a;  out.b = b;  out.c = c;  out.d = d;
out.nDiscordant = n;

out.chi2_cc = chi2_cc;
out.p_chi   = p_chi;
out.p_exact = p_exact;

out.Delta    = Delta;
out.Delta_CI = Delta_CI;  % now 1x2 interval

out.OR    = OR;
out.OR_CI = OR_CI;
end