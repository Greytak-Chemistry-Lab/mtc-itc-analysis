function varargout=getisotherm(varargin)
% getisotherm('filename',[scale_mole_ratio_cell],[scale_mole_ratio_syringe])
% scale_mole_ratio_cell: factor to multiply conc. in cell from file (default=1)
% norm_mole_ratio_syringe: factor to multiply conc. in syringe from file (default=1)
% This function takes the exported .txt data from nanoAnalyze instrument
% and create a structure
% To export from nanoAnalyze: open file in nanoAnalyze > Modeling > Export
% txt to file
% Note: THIS FUNCTION ONLY TAKES THE UNCORRECTED HEAT DATA.

if nargin < 1
    out.inj = [];
    out.Q = [];
    out.inj_vol= [];
    out.moles_syringe= [];
    out.moles_cell= [];
    out.cell_vol= [];
    out.dV_inj= [];
    out.Lt= [];
    out.Mt= [];
    out.mole_ratio =  [];
    out.V_inj= [];
    out.L_syringe= [];
    out.Mt0= [];
    out.dnL= [];
    out.dqdnL_expmt= [];
    out.colheaders= {};
    out.basename = [];

else

    filename=varargin{1};
    
    if(nargin >=2)
        scale_mole_ratio_cell=varargin{2};
    else
        scale_mole_ratio_cell=1;
    end
    
    if(nargin >=3)
        scale_mole_ratio_syringe=varargin{3};
    else
        scale_mole_ratio_syringe=1;
    end
    
    Lt_start=0; % initial conc of ligand in cell, molar, usually 0
    
    if(exist(filename,'file'))
        A=importdata(filename);
        data=A.data;
        % disp(data)
        % textdata=A.textdata;
        % The following attempts to accommodate files exported from
        % NanoAnalyze with model information at the top, which causes
        % importdata to underestimate the number of header lines.
        while(any(isnan(data(:,1:end))))
            data=data(2:end,:);
        end
        colheaders=A.colheaders;
    
        out.inj=data(:,1); % Number of injection
        out.Q=data(:,2); % Heat (uJ)
        out.inj_vol=data(:,3); % injection volume (uL)
        out.moles_syringe=data(:,4).*scale_mole_ratio_syringe; % SCALING TO MOLE_RATIO;
        out.moles_cell=data(:,5).*scale_mole_ratio_cell; % SCALING TO MOLE_RATIO;
        %out.mole_ratio=data(:,6); % moles titrant / moles titrate
        out.cell_vol=data(:,7);
        out.dV_inj=out.inj_vol*1e-6; % convert from uL to L
        out.Lt=out.moles_syringe/(out.cell_vol(1)*1e-6) + Lt_start; % convert from mol to conc (mol/L)
        out.Mt=out.moles_cell/(out.cell_vol(1)*1e-6); % convert from mol to conc (mol/L)
        out.mole_ratio = out.Lt./out.Mt; % RECALCULATING
        out.V_inj=cumsum(out.dV_inj); %
        out.L_syringe=(out.Lt(1)-Lt_start)/(out.dV_inj(1)/(out.cell_vol(1)*1e-6)); % conc of ligand in syringe
        out.Mt0=out.Mt(1)*(out.cell_vol(1)*1e-6)/((out.cell_vol(1)*1e-6)-out.dV_inj(1)); % conc of macromolecules in cell
        out.dnL=out.L_syringe*out.dV_inj; % moles of ligand injected each step
        out.dqdnL_expmt=(out.Q*1e-6)./out.dnL;
    
    
        out.colheaders=colheaders;
    
        [~, basename, ~]=fileparts(filename);
    
        out.basename=basename;
        fprintf([out.basename ' | ']);
        
        if nargin <3 || varargin{3} == 1
            fprintf(1,'Syringe comp. conc. %.3f mM | ',out.L_syringe*1e3);
        else
            fprintf(1,'New Syringe comp. conc. %.3f mM | ',out.L_syringe*1e3);
        end
    
        if nargin < 2 || varargin{2} == 1
           fprintf(1,'Cell comp. conc. %.3f uM \n',out.Mt0*1e6); 
        else
            fprintf(1,'New Cell comp. conc. %.3f uM \n',out.Mt0*1e6);
        end
    
        % write title(basename), to have a basename based title
        % OR, write legend(basename), to have a basename based legend
    else
        disp('Houston, we have a problem!.\n');
        return;
    end

end

    if(nargout>0)
        varargout{1}=out;
    end