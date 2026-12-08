function varargout = itc_error(varargin)

Sample = varargin{1};

if nargin >= 2
    Background =  varargin{2};
else
    Background = itcisotherm();
    Background.Q = zeros(length(Sample(1).Q),1);
    Background.mole_ratio = zeros(length(Sample(1).mole_ratio),1);
    Background.dnL = zeros(length(Sample(1).dnL),1);
    Background.dqdnL_expmt = zeros(length(Sample(1).dqdnL_expmt),1);
end

%
sample_size = size(Sample);
bkg_size = size(Background);

for i = 1:sample_size(2)
    Sample_Q(i,:) = Sample(i).Q;
    Sample_mole_ratio(i,:) = Sample(i).mole_ratio;
    Sample_dnL(i,:) = Sample(i).dnL;
end

Background_Q = zeros(1,length(Sample(1).Q));

for i = 1:bkg_size(2)
    if ~isempty(Background(i).Q)
        Background_Q(i,:) = Background(i).Q;
    else
        Background_Q(i,:) = zeros(1,length(Sample(1).Q));
        warning(['Fix! Fix!! Fix!!! Background(' num2str(i) ') is empty and considered as zero.'])
    end
end

[Sample_Q_error,            Sample_Q_mean           ] = std(Sample_Q,0,1);
[Sample_mole_ratio_error,   Sample_mole_ratio_mean  ] = std(Sample_mole_ratio,0,1);
[Sample_dnL_error,          Sample_dnL_mean         ] = std(Sample_dnL,0,1);

[Background_Q_error,        Background_Q_mean       ] = std(Background_Q,0,1);

% clear func_Q varlist vals errs
% syms SQ BQ
% func_Q(SQ,BQ) = SQ - BQ;
% varlist = [SQ BQ];
% 
% vals(:,1) = Sample_Q_mean;
% vals(:,2) = Background_Q_mean;
% 
% errs(:,1) = Sample_Q_error; % value of 
% errs(:,2) = Background_Q_error; % value of

% [Sample_Q_mean_cor, Sample_Q_error_cor] = PoE_analysis(func_Q,varlist,vals,errs);

Sample_Q_mean_cor = Sample_Q_mean - Background_Q_mean; % uJ
Sample_Q_error_cor = ( Sample_Q_error.^2 + Background_Q_error.^2 ).^(1/2); % uJ

% % clear func_dqdnL_expmt varlist vals errs
% % syms SQ_cor SdnL
% % func_dqdnL_expmt(SQ_cor,SdnL) = (SQ_cor.*1e-6)./SdnL;
% % varlist = [SQ_cor SdnL];
% 
% vals(:,1) = Sample_Q_mean_cor;
% vals(:,2) = Sample_dnL_mean;
% 
% errs(:,1) = Sample_Q_error_cor; % value of 
% errs(:,2) = Sample_dnL_error; % value of
% 
% [Sample_dqdnL_expmt_cor, Sample_dqdnL_expmt_error_cor] = PoE_analysis(func_dqdnL_expmt,varlist,vals,errs);

% TODO: Is it helpful to carry dqdnL (kJ/mol) around as a field? We only
% use it to plot and could re-calculate it then. Want to make sure it is
% NOT being calculated in anything iterated during curve fitting.
Sample_dqdnL_expmt_cor=(Sample_Q_mean_cor.*1e-6)./Sample_dnL_mean;
Sample_dqdnL_expmt_error_cor=(Sample_Q_error_cor*1e-6)./Sample_dnL_mean;

% TODO: Use reshape here to make everything column vectors?
out = Sample(1);
out.Q = Sample_Q_mean_cor';
out.Q_error = Sample_Q_error_cor';
out.mole_ratio = Sample_mole_ratio_mean';
out.mole_ratio_error = Sample_mole_ratio_error';
out.dnL = Sample_dnL_mean';
out.dnL_error = Sample_dnL_error';
out.dqdnL_expmt = Sample_dqdnL_expmt_cor';
out.dqdnL_expmt_error = Sample_dqdnL_expmt_error_cor';

if(nargout>0)
    varargout{1}=out;
end
end
