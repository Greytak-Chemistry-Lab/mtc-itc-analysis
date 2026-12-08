function out = plan_itc_dataset_generator(Mt0,L_syringe,V0,inj_vol)
% PLAN_ITC_DATASET_GENERATOR generates a expmts dataset structure with all
% known values for an ITC experiment, only except experimental heat data, Q.
%   - Mt0 = initial macromolecule conc in cell (mol/L)
%   - L_syringe = initial ligand conc in syringe (mol/L)
%   - V0 = ITC cel volume in L
%   - inj_vol = sequence of injection volume in L; it is a vector
%
% ============================ EXAMPLE SCRIPT: ===============================================
%
%   Mt0         = 17.6025e-6; (mol/L)
%   L_syringe   = 15.68e-3; (mol/L)
%   V0          = 950e-6; (L)
%   inj_vol     = ones(50,1)*5e-6; (L) - 5uL injection volume in each titration point
% 
%   expmts = plan_itc_dataset_generator(Mt0,L_syringe,V0,inj_vol);
%
% % === extracting data from the produced dataset ===
% Lt_start      = expmts.Lt_start;
% V_inj         = expmts.dataset.V_inj;
% fit_mask      = true(size(V_inj));
%
% % === creating a  guess structure to be consistant with global fit analysis ===
% guess.N1      = 132; % equivalency N
% guess.dH1     = -17e+03; % Change in enthalpy, J/mol
% guess.K1      = 50000; % Equilibrium constant, Ka (M^-1)
%
% % === defining thermodynamic model and extracting out data from the model ===
% mymodel       = Lb_single_site_delta_v(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask);
% dqmodel_A0    = mymodel(guess.N1,guess.dH1,guess.K1); % change in heat, dQ (J)
% dqdn_A0       = dqmodel_A0./expmts.dataset.dnL; % change in enthalpy, dH (J/mol injected)
%
% % === plotting the data (Mole Ratio vs kJ/mol)===
% figure(1);clf;
% plot(expmts.dataset.mole_ratio,dqdn_A0./1e3,'d')
% xlabel('Mole Ratio'); ylabel('\DeltaH (kJ/mol)')
%
% ============================ END OF EXAMPLE SCRIPT ===============================================
%
% This structure will be compatible for ABG lab's ITC global analysis
% === developed by Moinul, May, 2025 ===
% === version 1.0: created - May, 2025 ===


    % === creating empty expmts structure ===
    out.dataset = [];
    out.Lt_start = 0; % initial ligand conc in ITC cell in mol/L === usually Lt_start=0
    out.weight = 1; % set weight = 1 to treat all exmptl. conds. with equal weight regardless of number of replicates
    
    inj_vol = inj_vol(:); % converting it into a column vector
    Mt = Mt0*cumprod(1-(inj_vol/V0)); % mol/L - NC conc in each titration point
    
    Lt_cell=0; % initial conc of ligands in the cell
    % Lt_cell is different than Lt_start. Lt_cell is just to generate the
    % values for Lt at each titration point. Always keep Lt_cell=0
    for i=1:length(inj_vol)
              Lt_cell = Lt_cell*(1-inj_vol(i)/V0) + L_syringe*inj_vol(i)/V0;
              Lt(i,1) = Lt_cell; % mol/L – Ligand conc in each titration point
    end
    
    mole_ratio = Lt./Mt; % [Ligand]:[NC] mole_ratio
    
    dataset.inj = 1:length(inj_vol); dataset.inj = dataset.inj(:);
    dataset.Q = [];
    dataset.inj_vol= inj_vol.*1e6; % Injection vol (uL)
    dataset.moles_syringe= Lt*V0;
    dataset.moles_cell= Mt*V0;
    dataset.cell_vol= ones(length(inj_vol),1).*V0.*1e6;
    dataset.dV_inj= inj_vol;
    dataset.Lt= Lt;
    dataset.Mt= Mt;
    dataset.mole_ratio = mole_ratio;
    dataset.V_inj= cumsum(inj_vol);
    dataset.L_syringe= L_syringe;
    dataset.Mt0= Mt0;
    dataset.dnL= dataset.L_syringe*dataset.dV_inj;
    dataset.dqdnL_expmt= [];
    dataset.colheaders= {};
    dataset.basename = [];
    
    out.dataset=dataset;

end