%% Global analysis and background/replicate handling: single site association and exchange demo
% Attribution: Greytak Chemistry Laboratory - University of South Carolina.
% Copyright Andrew B Greytak 2026 with applicable rights reserved by USC
% github.com/greytak-chemistry-lab/mtc-itc-analysis
% See projectname/LICENSE.md file for license info
%
% Upgrades to functionality, user interface, commenting will be made here
% Success can be translated to other models!

% ensure matlab-itc functions is at the top of your path 
% setup_abg('mtc-itc-analysis')

%% Load experimental data
clear;clc;

inputdir=fullfile(getpref('greytaklab','customtoolboxpath'), ...
    'mtc-itc-analysis','og','example_data','Ca_EDTA');

% Cell array (1D) with element for each experiment with different conditions
% Within each experiment, there is a structure array (1D) of replicates
% expmts{experiment_number}(replicate_number).name='filename'
% expmts{experiment_number}(replicate_number).some_parameter=value
%
% NOTE: most parameters are read from the file. User is responsible for
% grouping runs into "experiments" with different conditions and
% "replicates" with the same conditions for display purposes.

default_expmt_params=struct('dataset','',... filename placeholder
    'Lt_start',0, ... initial ligand conc. in cell, usually 0 (Molar)
    'weight',1);

clear sample_runs background_runs
% sample_runs{experimental condition number}(replicate number)
sample_runs{1}(1)=getisotherm(fullfile(inputdir,'nuwa_march_2023/Ca_EDTA_1.xls'));
sample_runs{1}(2)=getisotherm(fullfile(inputdir,'nuwa_march_2023/Ca_EDTA_2.xls'));
sample_runs{1}(3)=getisotherm(fullfile(inputdir,'nuwa_march_2023/Ca_EDTA_3.xls'));
sample_runs{2}(1)=getisotherm(fullfile(inputdir,'jennii_april_2023/JB1-148A_ca-edta.xlsx'));
sample_runs{2}(2)=getisotherm(fullfile(inputdir,'jennii_april_2023/JB1-148B_ca-edta.xlsx'));

% a background run structure must be defined for every experimental
% conidtion: if not available, use blank
background_runs{1}(1)=getisotherm();
background_runs{2}(1)=getisotherm();

% plotting initial data set
initial_plot_global_fit(sample_runs,background_runs)

% data reduction: produces one dataset per experimental condition using the
% average of all backgrounds for that condition, if available
for i = 1:length(sample_runs)
    expmts(i)           = default_expmt_params;
    expmts(i).dataset   = itc_error_no_syms(sample_runs{i},background_runs{i});
    % weight of each exmptl. cond. in curve fit depends on no. of replicates
    expmts(i).weight    = length(sample_runs{i}); 
    % This is probably what you want, but set weight = 1 to treat all
    % exmptl. conds. with equal weight regardless of number of replicates
end

%% initial guess parameters: 
% THE ORDER OF THE GUESS STRUCTURE FIELDS MUST MATCH THE MODEL PARAMETER 
% SEQUENCE EXPECTED BY THE MODEL (by the function handle that's returned
% when the wrapper script is called)
clear guess
% for single site
guess.N1    = 1;         % number of sites per macromolecule
guess.dH1   = -15e3;     % delta H, J/mol
guess.K1    = 1e6;      % association constant, M^-1

% for two site
% guess.N1    = 0.5;         % number of sites per macromolecule
% guess.dH1   = -15e3;     % delta H, J/mol
% guess.K1    = 1e6;      % association constant, M^-1
% guess.N2    = 0.5;         % number of sites per macromolecule
% guess.dH2   = -15e3;     % delta H, J/mol
% guess.K2    = 1e6;      % association constant, M^-1

% guess.qdil=0;         % optional constant heat per injection

% Initial guess values given above may either be a scalar (applied to all
% experiments), or a vector with one value per experiment (used in cases
% where a parameter is expected to vary systematically). Here we build
% out initial guess values for all experiments.;
fn = fieldnames(guess);
for i = 1:length(fn)
    guess.(fn{i})(1, length(guess.(fn{i}))+1 : length(expmts)) = guess.(fn{i})(1);
end

fit=guess; % initialize fit to initial guess

% titration points to ignore: currently applied globally
excluded_indices=[ 1 ];

%% fit with varying set of parameters

% the sequence of the 'arg_vary' should be exactly same order as the
% variables are in for 'mymodel'. As it pulls the variable names from
% guess, the vaiables in the guess also needs to maintain the same order

% % % For single site association model, without LAt ==========================================================================
% % % EDIT HERE =================================== choose parameter(s) to optimize and do fit
% ======================  N   dH   K  ============
arg_shared   =logical([   1   1    1 ]); % select arguments to vary: 1=global, 0=local
arg_vary     =logical([   0   0    0 ]); % select arguments to vary: 1=vary, 0=fix

% specify aprropriate model in here ==============
model_str = 'Lb_single_site_delta_v';

% the engine for calculating error and to produce solution(s)
[rmsd, fit] = itc_global_errorfcn(expmts, guess, fit, excluded_indices, arg_vary, arg_shared,model_str);
fit.RMSD = rmsd; % uJ/inj
disp(fit)

% Display optimized result 
my_func_plot(expmts,guess,fit,excluded_indices,model_str)
% ============================================================================================================================


% For single site exchange model, with LAt ==========================================================================
% EDIT HERE =================================== choose parameter(s) to optimize and do fit
% ======================  N   dH   K  ============
% arg_shared   =logical([   1   1    1 ]); % select arguments to vary: 1=global, 0=local
% arg_vary     =logical([   0   0    0 ]); % select arguments to vary: 1=vary, 0=fix
% 
% % specify aprropriate model in here ==============
% model_str = 'Lb_single_site_exch_delta_v';
% LAt = @(p, Mt0) (p(1) * Mt0);   % p(1) = N1 (current iterate, for more than 1 site, p(4)=N2, p(7)=N3, ...), returns LAt :::: LAt as a function handle .
% % LAt = 5e-3; % mol/L    :::: LAt as a fixed value .
% 
% % the engine for calculating error and to produce solution(s)
% [rmsd, fit] = itc_global_errorfcn(expmts, guess, fit, excluded_indices, arg_vary, arg_shared,model_str,LAt);
% fit.RMSD = rmsd; % uJ/inj
% disp(fit)

% Display optimized result 
% my_func_plot(expmts,guess,fit,excluded_indices,model_str,LAt)
% ============================================================================================================================


%% local function for plotting the initial guess data as well as optimized result

function [] = my_func_plot(expmts,guess,fit,excluded_indices,model_str,varargin)

if nargin > 5
    LAt = varargin{1};
end

figure(11);clf
figure(12);clf

% setting up row, column number for subplot
if length(expmts) == 1
    s_row = 1; s_col = 1; % s_row, s_col = number of row and column for subplot
elseif length(expmts) >= 2 && length(expmts) <= 4
    s_row = 2; s_col = 2;
else
    s_col = 3;
    if fix(length(expmts)/s_col)<length(expmts)/s_col
        s_row = fix(length(expmts)/s_col)+1;
    elseif fix(length(expmts)/s_col) == length(expmts)/s_col
        s_row = fix(length(expmts)/s_col);
    end
end

% Extract field names and values from the fit structure
fieldNames = fieldnames(guess);
fieldValues = struct2cell(fit);

% for plotting the data with inital guess
for theexpmt=1:length(expmts)

    fprintf(1,'Experiment %d\n',theexpmt)

    % read varying experimental parameter(s) out of structure 
    Lt_start=expmts(theexpmt).Lt_start;

    % unpack data and organize variables -- order of steps here is important
    V0=expmts(theexpmt).dataset.cell_vol(1)*1e-6; % cell active volume, liters
    injections=expmts(theexpmt).dataset.inj;
    dq_expmt=expmts(theexpmt).dataset.Q*1e-6; % convert from uJ to J
    dV_inj=expmts(theexpmt).dataset.dV_inj; % injection vol (L)
    Lt=expmts(theexpmt).dataset.Lt + Lt_start; % ligand conc (mol/L)
    Mt=expmts(theexpmt).dataset.Mt; % macromolecule conc (mol/L)
    mole_ratio=Lt./Mt; % also found in file, but we calculate it here
    V_inj=cumsum(dV_inj);
    L_syringe=(Lt(1)-Lt_start)/(dV_inj(1)/V0);
    Mt0=Mt(1)*V0/(V0-dV_inj(1));
    fprintf(1,'Expmt. %d: Syringe ligand conc. %.1f uM \n',theexpmt,L_syringe*1e6)
    fprintf(1,'Expmt. %d: Cell macromol. conc. %.3f uM \n',theexpmt,Mt0*1e6)
    dnL=L_syringe*dV_inj; % moles of ligand injected each step
    dqdnL_expmt=dq_expmt./dnL;
    fit_mask=true(size(V_inj));
    if(exist('excluded_indices','var'))
        fit_mask(excluded_indices)=0;
    end

    % Dynamically assign the values from the fit structure
    param_values = cell(1, length(fieldNames));
    for k = 1:length(fieldNames)
        param_values{k} = fieldValues{k}(theexpmt);
    end
    param_values = cell2mat(param_values);

    if exist('LAt','var') && ~isempty(LAt)
        if isa(LAt,'function_handle')
            % LAt depends on local parameter values
            LAt_val = LAt(param_values, Mt0);
        else
            % LAt is a fixed numeric value
            LAt_val = LAt;
        end
        model_str_2nd = '(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask,LAt_val)';
    else
        % LAt does not exist and this is entirely an assocication model
        model_str_2nd = '(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask)';
    end
    mymodel = [model_str model_str_2nd];
    mymodel = eval(mymodel); % creating the function handle for the wrapper function

    vals = num2cell(param_values);
    dq_model = mymodel(vals{:});
    
    % plot heat vs injection number
    figure(11);
    subplot(s_row,s_col,theexpmt); hold all;
    % errorbar plot
    er = errorbar(injections(fit_mask),expmts(theexpmt).dataset.Q(fit_mask), ...
        expmts(theexpmt).dataset.Q_error(fit_mask),'k');
    er.LineStyle = 'none';
    h1=plot(injections,dq_expmt*1e6,'ks', ...
        injections(fit_mask),dq_expmt(fit_mask)*1e6,'bs', ...
        injections(fit_mask),dq_model*1e6,'r-');
    box on;
    xlim([0 injections(end)])
    % ylim([0 max(ylim)])
    yline(0)
    xlabel('Injection No.')
    ylabel('uJ')
    title(['E' num2str(theexpmt)  ...
        ', [L_{syr}]=', num2str(L_syringe*1e6,'%.1f') ' uM, Mt0=', num2str(Mt0*1e6,'%.1f') ' uM'])

    % plot kJ/mol vs mole ratio
    figure(12);
    subplot(s_row,s_col,theexpmt); hold all;

    dn=dV_inj.*L_syringe;
    dqdn_expmt=dq_expmt./dn;
    dqdn_model=dq_model./dn(fit_mask);
    % errorbar plot
    er = errorbar(mole_ratio(fit_mask),expmts(theexpmt).dataset.dqdnL_expmt(fit_mask)/1e3, ...
        expmts(theexpmt).dataset.dqdnL_expmt_error(fit_mask)/1e3,'k');
    er.LineStyle = 'none';
    h2=plot(mole_ratio,dqdn_expmt/1e3,'ks', ...
        mole_ratio(fit_mask),dqdn_expmt(fit_mask)/1e3,'bs', ...
        mole_ratio(fit_mask),dqdn_model/1e3,'r-');
    box on;
    xlim([0 max(mole_ratio)])
    yline(0)
    % ylim([0 max(ylim)])
    xlabel('Mole ratio [L]:[M] in cell')
    ylabel('kJ / (mol injected)')
    title(['E' num2str(theexpmt) ...
        ', [L_{syr}]=', num2str(L_syringe*1e6,'%.1f') ' uM, Mt0=', num2str(Mt0*1e6,'%.1f') ' uM'])

end

end
