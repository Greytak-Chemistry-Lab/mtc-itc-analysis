function mymodel_f=Lb_single_site_delta_v(V0,Mt0,Lt_start,L_syringe,V_inj,fit_mask)
% isotherm simulation for single site association (Langmuir)
%
% Returns a function handle mymodel_f. The function handle will return a
% series of heat responses (expressed as dq in Joules) as a function of N,
% delta H, and K, using the info passed to this function as shown above.
% Length of V_inj should equal the number of injections (initial is assumed
% to be 0) fit_mask is logical vector the size of V_inj that is true for
% points we want to use in fit
% Depends on Lb_single_site.m
% NOTE: This version returns dq, instead of dq/dL0, which should simplify
% development of new scripts and comparison of results to output from
% NanoAnalyze. It also uses the iterative approach to displaced volume used
% by NanoAnalyze. Old scripts will need to be adjusted to use the heats
% returned by this function: consider Lb_single_site_delta_v_dqdL0_NA.m
% instead.

n_inj=length(V_inj);
Lt=zeros(n_inj,1);
Mt=zeros(n_inj,1);
V_inj=reshape(V_inj,length(V_inj),1);
dV_inj=diff([0 ; V_inj]); % right now V_inj is total volume injected after each point


function [dq, Lb]=myfunc(N,dH,K)

% initialize amount of ligand bound
Mt_old=Mt0;
Lt_old=Lt_start;
Lb_old=Lb_single_site(K,Mt_old,N,Lt_old);

% define variables to hold dq and Lb for each injection
dq=zeros(size(Lt));
Lb=zeros(size(Lt));

for(j=1:length(Lt))
    % calculate new total concentrations at end of each titration
    Mt(j)=Mt_old*(V0 - dV_inj(j))/V0; 
    Lt(j)=Lt_old*(V0 - dV_inj(j))/V0 + L_syringe*dV_inj(j)/V0;
        
    % calculate bound concentration
    Lb(j)=Lb_single_site(K,Mt(j),N,Lt(j));
    
    % determine enthalpy change from change in Lb. TA approach is to ignore
    % any possible heat from ejected portion of previous cell contents
    Lb_old=Lb_old*(V0 - dV_inj(j))/V0;
    dq(j)=(Lb(j) - Lb_old)*V0*dH;
    
    % update old values prior to next step
    Mt_old=Mt(j);
    Lt_old=Lt(j);
    Lb_old=Lb(j);
end

% disp([[Lt Mt].*V0])
dq=dq(fit_mask);

end

mymodel_f=@myfunc;

end