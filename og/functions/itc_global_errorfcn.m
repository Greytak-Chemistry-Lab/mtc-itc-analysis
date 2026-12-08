function [global_RMSD, global_fit] = itc_global_errorfcn(expmts, guess, fit, excluded_indices, arg_vary, arg_shared,model_str,varargin)
%ITC_GLOBAL_ERRORFCN Fits ITC (Isothermal Titration Calorimetry) data using
%a single site association binding model.
%
% This function performs a global fitting of ITC data for a single site
% binding model, optimizing shared and experiment-specific parameters
% across multiple experiments. The optimization aims to minimize the Root
% Mean Square Deviation (RMSD) between experimental and model data. For a
% perfect fit, the RMSD with a unit of uJ/injection should be comparable to
% instrument noise (typically: avarage integreted heat signals from
% solvent-solvent runs).
%
% Inputs:
%   - expmts: A structure array containing the experimental data and parameters for multiple ITC experiments.
%   - guess: A structure containing the initial guess for the model parameters.
%   - fit: A structure containing the initial fit values for the model parameters.
%   - excluded_indices: Indices of experimental data points to exclude from fitting.
%   - arg_vary: A logical array indicating which model parameters are to be varied during optimization.
%   - arg_shared: A logical array indicating which model parameters are shared among all experiments.
%   - model_str : Specify the wrapper function of any specified model, i.e., Lb_single_site_exch_delta_v or Lb_single_site_delta_v etc
%   - LAt [optional] : initial bound ligand concentration
% Outputs:
%   - global_RMSD: RMSD after global optimization.
%   - global_fit: fit results after global optimization
%
% version 1.0 - June 2024, by Moinul (function is created)
% version 1.1 - August 2025 by Moinul (improved nested function's name, variable's name, and commenting)
% version 1.2 - August 2026 by Moinul (included the capability of passing specific thermodynamic model as an input, makes the errorfunction even more dynamic.
%
% see also: getisotherm initial_plot_global_fit itc_error_no_syms
% itc_global_errorfcn_template_script

% optional initial ligand concentration in mol/L
if nargin > 7
    LAt = varargin{1};
end

% Identify the variables to be varied globally and those specific to individual experiments.
global_arg = arg_shared & arg_vary; % Variables to be varied globally in all experiments (shared)
local_arg = ~arg_shared & arg_vary; % Variables to be varied for locally for a specific experiment

% Get the field names of the initial guess structure.
fieldNames = fieldnames(guess); 

% Checking if the guess structure is correct
if mod(length(fieldNames), 3) ~= 0
    errMsg = sprintf(['Error: guess structure has to be a multiple of 3 components. For example:\n' ...
                      'guess.N\nguess.dH\nguess.K']); error(errMsg); return; 
end

% if all parameters are global, then pass to a shorter optimization
% function to have a global fit. Otherwise it will go through full
% optimization process. 
if all(arg_shared)
    local_arg = arg_vary;
    [global_RMSD, global_fit] = local_RMSD_optimization(expmts, fit);
    global_fit.RMSD=global_RMSD;
else
    [global_RMSD, global_fit] = global_RMSD_optimization(expmts, fit);
    global_fit.RMSD=global_RMSD;
end


% ------------- global optimization function ------------------
function [global_RMSD, global_fit] = global_RMSD_optimization(expmts, fit)
    % GLOBAL_RMSD_OPTIMIZATION optimized the global_RMSD for all the
    % experiments that are provided, and returns global_RMSD, and
    % global_fit results for all experiment. 

    % Define the error function for the optimization
    global_error_func = @(varargin) global_RMSD_calc(varargin);
    
    % Find the indices of the parameters to be varied.
    global_vary_idx = find(global_arg);
    
    % Generate variable names for the parameters.
    for i = 1:length(fieldNames)
        global_var_str{i} = ['fit.' fieldNames{i}];
    end
    
    % Replace the variable names with the corresponding indices in the optimization vector.
    for i = 1:length(global_vary_idx)
        global_var_str{global_vary_idx(i)} = ['x(' num2str(i) ')'];
    end
    
    % Create the fitting function string and evaluate it to define the fitting function.
    global_fit_func = [];
    global_fit_func_str = ['global_fit_func=@(x) global_error_func(' strjoin(global_var_str, ',') ');'];
    eval(global_fit_func_str);
    
    % Set up the initial solution vector for the parameters to be optimized.
    global_soln = [];
    for i = 1:length(fieldNames)
        fit_val = eval(['fit.' fieldNames{i}]);
        global_soln_var(i) = fit_val(1); % as the variables to vary here, all of them are shared; just pick from the first one
    end
    global_soln = global_soln_var(global_arg);
    
    % Perform the optimization using fminsearch to minimize the error function.
    [global_soln, global_RMSD] = fminsearch(@(x) global_fit_func(x), global_soln, optimset('MaxFunEvals', 1e8));
    
    
    % --------------------global RMSD calculator--------------------------------------------------
    function [total_RMSD, fit_cumulative] = global_RMSD_calc(varargin)
        % GLOBAL_RMSD_CALC calculates a global RMSD for all experimetns
        % cumulatively and feed to global_RMSD_optimization function to
        % optimze the global RMSD to get an optimized fit solution
        
        clear global_fix_var global_vary_var global_varargin_data

        % Convert varargin to a numeric array
        global_varargin_data = varargin{1};
    
        % finding and assigning values for the parameters that needs to be fixed during global optimization. 
        global_fix_idx = find(~global_arg); 
        global_fix_var = zeros(length(expmts),length(fieldNames)); 
        for i = 1:length(global_fix_idx)
            global_fix_var(:,global_fix_idx(i)) = global_varargin_data{1,global_fix_idx(i)};
        end  
    
        % assigning values for the parameters that needs to be varied during global optimization.
        global_vary_var = zeros(length(expmts),length(fieldNames)); % parameters that needs to be varied during global optimization. 
        for i = 1:length(expmts)
            for j = 1:length(global_vary_idx)
                global_vary_var(i,global_vary_idx(j)) = global_varargin_data{1,global_vary_idx(j)};
            end
        end  
        
        global_parameter_val = global_fix_var + global_vary_var; % matrix of globally fix and varying parameters
        
        total_RMSD=0; % uJ RMSD per injection point
        total_inj_points=0; % initiating counting of the number of data points

        % initializing expmts loop for global_RMSD_calc
        for expmt_idx_global = 1:length(expmts) 
            expmt_local = expmts(expmt_idx_global);

            global_var_soln = global_parameter_val(expmt_idx_global,:);

            for i = 1:length(fieldNames)
                fit_local.(fieldNames{i}) = global_var_soln(i); 
            end
            
            % Nested function to calculate the RMSD for a single experiment.
            [RMSD_local, fit_local] = local_RMSD_optimization(expmt_local, fit_local);
           
            for i = 1:length(fieldNames)
                fit_cumulative(expmt_idx_global,i) = fit_local.(fieldNames{i});
            end

            % Create a mask for the data points to fit
            abstract_num = [];
            abstract_num = expmts(expmt_idx_global).dataset.V_inj;
            fit_mask = true(size(abstract_num));
            if(exist('excluded_indices', 'var'))
                fit_mask(excluded_indices) = 0;
            end
            % Calculate the RMSD between experimental and model data
            points_compared = length(abstract_num(fit_mask));
            squared_error = (RMSD_local^2)*points_compared; % resynthesizing the squared error
            total_RMSD=sqrt( ( total_inj_points*total_RMSD^2 + squared_error )/(total_inj_points + points_compared) );
            total_inj_points=total_inj_points + points_compared;

        end % End of expmts loop for global_RMSD_calc
        
        % creating the fit structure for global_fit
        for i = 1:length(expmts)
            for j = 1: length(fieldNames)
                global_fit.(fieldNames{j})(i) = fit_cumulative(i,j);
            end
        end % end of fit structure loop

    end % End of global_RMSD_calc

end % global_RMSD_optimization


% --------------------local RMSD optimization--------------------------------------------------
function [local_RMSD, local_fit] = local_RMSD_optimization(local_expmt, local_fit)
    % LOCAL_RMSD_OPTIMIZATION function works for two cases 1) if all the
    % parameters are shared globally, then this function directly
    % calculates global RMSD for all experments. In that case, local_expmt
    % = expmts, meaning you need to feed all the experiments in here. And
    % it will generate a global fit, meaning local_fit=global_fit. Note
    % that, in this case, the local_arg=arg_vary 2) if at least one of the
    % parameters are not globally shared, then it will receive a single
    % experiment as local_experiment and optimize locally for local_arg and
    % will return a fit result as well as local RMSD for locally optimized
    % results for that experiment only. This will be fed to
    % global_RMSD_calc function for further global optimization. 
    
    % Define the error function
    local_error_func = @(varargin) local_RMSD_calc(varargin);
    
    % Find the indices of variables to vary
    local_vary_idx = find(local_arg);

    % Generate local variable names
    for i = 1:length(fieldNames)
        local_var_str{i} = ['local_fit.' fieldNames{i}];
    end
    
    % Replace variable names for the variables to vary
    for i = 1:length(local_vary_idx)
        local_var_str{local_vary_idx(i)} = ['x(' num2str(i) ')'];
    end
    
    local_fit_func = [];
    local_fit_func_str = ['local_fit_func=@(x) local_error_func(' strjoin(local_var_str, ',') ');'];
    
    % set up for mysolution
    local_soln = [];
    for i = 1:length(fieldNames)
        fit_val = eval(['local_fit.' fieldNames{i}]);
        local_soln_var(i) = fit_val(1); % as the variables to vary here, all of them are shared; just pick from the first one
    end

    local_soln = local_soln_var(local_arg);
    eval(local_fit_func_str);
    [local_soln, local_RMSD] = fminsearch(@(x) local_fit_func(x), local_soln, optimset('MaxFunEvals', 1e8));
    
    for i = 1:length(local_vary_idx)
       for j = 1:length(local_expmt) 
        local_fit.(fieldNames{local_vary_idx(i)})(j) = local_soln(i); % as all the parameters are shared among the experiment
       end
    end
    
    % --------------------nested22_global_rmsd_calc--------------------------------------------------
    % Nested function for RMSD calculation
    % Returns RMSD for a set of input parameter, initiated by fminsearch
    % function. Can call as a helper hand of fminsearch
    function RMSD_local = local_RMSD_calc(varargin)
      
        % Convert varargin to a numeric array
        local_varargin_data = varargin{1};
      
        clear local_var_vary local_fix_var
        local_fix_idx = find(~local_arg);
        
        local_fix_var = zeros(length(local_expmt),length(fieldNames));
    
        for i = 1:length(local_fix_idx)
            local_fix_var(:,local_fix_idx(i)) = local_varargin_data{1,local_fix_idx(i)};
        end
    
        local_var_vary = zeros(length(local_expmt),length(fieldNames)); % local variables needs to be varied
    
        for i = 1:length(local_expmt)
            for j = 1:length(local_vary_idx)
                local_var_vary(i,local_vary_idx(j)) = local_varargin_data{1,local_vary_idx(j)};
            end
        end
       
        local_parameter_val = local_fix_var + local_var_vary; % parameter matrix for this set of expmt(s)
     
        RMSD_local=0; % uJ RMSD per point
        total_inj_data_points=0; % initialize total points
        
        % Initialization of expmts loop for local_RMSD_calc
        for expmt_idx_local = 1:length(local_expmt)
            % Read varying experimental parameter(s) out of structure 
            Lt_start = local_expmt(expmt_idx_local).Lt_start; % Extract starting ligand concentration from the experimental structure
        
            % Unpack data and organize variables -- order of steps here is important
            V0 = local_expmt(expmt_idx_local).dataset.cell_vol(1) * 1e-6; % Cell active volume, liters
            dq_expmt = local_expmt(expmt_idx_local).dataset.Q * 1e-6; % Convert from uJ to J
            dV_inj = local_expmt(expmt_idx_local).dataset.dV_inj; % Injection vol (L)
            Lt = local_expmt(expmt_idx_local).dataset.Lt + Lt_start; % Ligand conc (mol/L)
            Mt = local_expmt(expmt_idx_local).dataset.Mt; % Macromolecule conc (mol/L)
            V_inj = cumsum(dV_inj);
            L_syringe = (Lt(1) - Lt_start) / (dV_inj(1) / V0);
            Mt0 = Mt(1) * V0 / (V0 - dV_inj(1));
            
            % Create a mask for the data points to fit
            fit_mask = true(size(V_inj));
            if(exist('excluded_indices', 'var'))
                fit_mask(excluded_indices) = 0;
            end
              
            % calculating dq, based on specified model_str ==========================================
            
            % isolating individual experiment parameter values
            local_param_val_theexpmt = local_parameter_val(expmt_idx_local,:);

            % Find LAt, which is the inital bound ligand concentration, and
            % required for the explicit solution of an exchange model. For
            % association model it is not ncessary, hence, will be skipped
            % automatically.
            if exist('LAt','var') && ~isempty(LAt)
                if isa(LAt,'function_handle')
                    % LAt depends on local parameter values
                    LAt_val = LAt(local_param_val_theexpmt, Mt0);
                else
                    % LAt is a fixed numeric value
                    LAt_val = LAt;
                end
                model_str_2nd = '(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask,LAt_val)';
            else
                % if LAt is not present i.e., for association model
                model_str_2nd = '(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask)';
            end
            mymodel = [model_str model_str_2nd];
            mymodel = eval(mymodel); % creating the function handle for the given wrapper function
            
            vals = num2cell(local_param_val_theexpmt);
            dq_model = mymodel(vals{:}); % evaluating the given thermodynamic model based on given Ns,dHs, and Ks
            
            % Calculate the RMSD between experimental and model data
            points_compared = length(dq_model);
            lack_of_fit = local_expmt(expmt_idx_local).weight * (1e6 * norm(dq_expmt(fit_mask) - dq_model))^2; % uJ^2
            pure_error = local_expmt(expmt_idx_local).weight * sum(local_expmt(expmt_idx_local).dataset.Q_error(fit_mask).^2); % uJ^2
            squared_error = pure_error + lack_of_fit; % uJ^2
            RMSD_local=sqrt( ( total_inj_data_points*RMSD_local^2 + squared_error )/(total_inj_data_points + points_compared) ); % uJ
            total_inj_data_points=total_inj_data_points + points_compared;
            
        end % End of expmts loop for local_RMSD_calc
        
    end % End of local_RMSD_calc

end % End of local_RMSD_optimization

end % End of main function : qd_fit_itc_single_site_global_errorfcn_v_moinul