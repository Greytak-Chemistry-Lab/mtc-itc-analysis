function out=Lb_single_site(K,Mt,N,Lt)
% solver for bound ligand concentration, single site association (Langmuir)
%
% solves for total concentration of bound ligand, using identical
% independent sites (Langmuir) model. Parameters are association constant
% K, total macromolecule conc. Mt (molar), number of sites per macromol. N,
% and total ligand concentration Lt (molar).
% Called by Lb_single_site_delta_v.m, no dependencies

% analytical
a=1;
b=-(N*Mt + Lt + K^-1);
c=N*Mt*Lt;

if(exist('notify_abg')==2)
    notify=@notify_abg;
else
    notify=@(note,level) disp(note);
end

if(Lt<=0)
    out=0;
    notify('Lb_single_site: Lt was less than or equal to zero.',0);
elseif(N<=0)
    out=0;
    notify('Lb_single_site: N was less than or equal to zero.',1);
elseif(K<=0)
    out=0;
    notify('Lb_single_site: K was less than or equal to zero.',1);
else
    out=roots([a b c]);
    out=out(out<Lt);
end

% graphical: this dies for large K's because it hits Inf 
% Q = @(Lb) Lb/((N*Mt - Lb)*(Lt - Lb));
% out=fzero(@(Lb) Q(Lb)-K,0.5*Lt);
