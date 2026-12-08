function [] = initial_plot_global_fit(sample_runs,background_runs)
% this function intended to plot the raw data of all experiments and
% backgrounds for global fit
% MUST HAVE CONDITIONS
%   1) number of experiments should be same for both sample and backgrounds
%   2) structure of sample_runs and background_runs should be as such
%           sample_runs{experimental condition number}(replicate number)
%           background_runs{experimental condition number}(replicate number)
%   3) replicate number can be different at different 'experimental conditions'
%   4) a background run structure must be defined for every experimental
%       conidtion: if not available, use blank as such
%               background_runs{1}(1)=itcisotherm();

warning('off','all') % turning off all the warnings it might generate

% plot all the replicates in all experiment

% plot heat vs injection number
figure(33);clf;
for i = 1:length(sample_runs)
    clear lgdstr
    % plotting sample runs
    for j = 1:length(sample_runs{i})
        subplot(2,length(sample_runs),i);hold all;
        plot(sample_runs{i}(j).inj,sample_runs{i}(j).Q,'s-.','LineWidth',1)
        box on;
        xlabel('Injection No.')
        ylabel('uJ')
        lgdstr{j} = ['Repl: ' num2str(j)];
        legend(lgdstr,'Box','off','Location','best')
        if ~isempty(sample_runs{i}(j).Mt0*1e6)
            sample_Mt0 = sample_runs{i}(j).Mt0*1e6;
        else
            sample_Mt0 = 0;
        end
        if ~isempty(sample_runs{i}(j).L_syringe*1e6)
            sample_L_syr = sample_runs{i}(j).L_syringe*1e6;
        else
            sample_L_syr = 0;
        end
        title(['Expm: ' num2str(i) ...
            ', [Mt0]=', num2str(sample_Mt0,'%.1f') ' uM' ...
            ', [L_{syr}]=', num2str(sample_L_syr,'%.1f') ' uM'])
    end
    legend AutoUpdate off
    yline(0)

    % plotting background runs
    clear lgdstr
    for k = 1:length(background_runs{i})
        subplot(2,length(sample_runs),length(sample_runs)+i);hold all;
        plot(background_runs{i}(k).inj,background_runs{i}(k).Q,'s-.','LineWidth',1)
        box on;
        xlabel('Injection No.')
        ylabel('uJ')
        lgdstr{k} = ['Repl: ' num2str(k)];
        legend(lgdstr,'Box','off','Location','best')
        if ~isempty(background_runs{i}(k).Mt0*1e6)
            bkg_Mt0 = background_runs{i}(k).Mt0*1e6;
        else
            bkg_Mt0 = 0;
        end
        if ~isempty(background_runs{i}(k).L_syringe*1e6)
            bkg_L_syr = background_runs{i}(k).L_syringe*1e6;
        else
            bkg_L_syr = 0;
        end
        title(['Expmt(Bkg): ' num2str(i) ...
            ', [Mt0]=', num2str(bkg_Mt0,'%.1f') ' uM' ...
            ', [L_{syr}]=', num2str(bkg_L_syr,'%.1f') ' uM'])
    end
    legend AutoUpdate off
    yline(0)
end

% plot kJ/mol vs mole ratio
figure(34);clf;
for i = 1:length(sample_runs)
    clear lgdstr
    % plotting sample runs
    for j = 1:length(sample_runs{i})
        subplot(2,length(sample_runs),i);hold all;
        plot(sample_runs{i}(j).mole_ratio,sample_runs{i}(j).dqdnL_expmt/1e3,'s-.','LineWidth',1)
        box on;
        xlabel('Mole ratio [L]:[M] in cell')
        ylabel('kJ / (mol injected)')
        lgdstr{j} = ['Repl: ' num2str(j)];
        legend(lgdstr,'Box','off','Location','best')
        if ~isempty(sample_runs{i}(j).Mt0*1e6)
            sample_Mt0 = sample_runs{i}(j).Mt0*1e6;
        else
            sample_Mt0 = 0;
        end
        if ~isempty(sample_runs{i}(j).L_syringe*1e6)
            sample_L_syr = sample_runs{i}(j).L_syringe*1e6;
        else
            sample_L_syr = 0;
        end
        title(['Expm: ' num2str(i) ...
            ', [Mt0]=', num2str(sample_Mt0,'%.1f') ' uM' ...
            ', [L_{syr}]=', num2str(sample_L_syr,'%.1f') ' uM'])
    end
    legend AutoUpdate off
    yline(0)

    % plotting background runs
    clear lgdstr
    for k = 1:length(background_runs{i})
        subplot(2,length(sample_runs),length(sample_runs)+i);hold all;
        plot(background_runs{i}(k).mole_ratio,background_runs{i}(k).dqdnL_expmt/1e3,'s-.','LineWidth',1)
        lgdstr{k} = ['Repl: ' num2str(k)];
        legend(lgdstr,'Box','off','Location','best')
        box on;
        xlabel('Mole ratio [L]:[M] in cell')
        ylabel('kJ / (mol injected)')
        legend(lgdstr,'Box','off','Location','best')
        if ~isempty(background_runs{i}(k).Mt0*1e6)
            bkg_Mt0 = background_runs{i}(k).Mt0*1e6;
        else
            bkg_Mt0 = 0;
        end
        if ~isempty(background_runs{i}(k).L_syringe*1e6)
            bkg_L_syr = background_runs{i}(k).L_syringe*1e6;
        else
            bkg_L_syr = 0;
        end
        title(['Expmt(Bkg): ' num2str(i) ...
            ', [Mt0]=', num2str(bkg_Mt0,'%.1f') ' uM' ...
            ', [L_{syr}]=', num2str(bkg_L_syr,'%.1f') ' uM'])
    end
    legend AutoUpdate off
    yline(0)
end

warning('off','all')