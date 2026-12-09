# matlab toolbox for chemists: mtc-itc-analysis
General information for Greytak lab’s mtc-itc-analysis

Andrew Greytak’s research lab, University of South Carolina

NOTE: The functions and scripts in this repository depend on the core 
setup in mtc-abg-core: you should install and configure Matlab to work 
with that repository before attempting to use this one, and you should 
review the guide stored there for general instructions on how our 
repositories are organized, how to navigate help information, and how to 
contribute changes.  

This repository is intended for analysis of isothermal titration 
calorimetry (ITC) data, with an emphasis on nanocrystals (including quantum 
dots), supramolecular interactions, and multiple-run analysis that are not 
easily treated with vendor software such as TA’s NanoAnalyze.

Several thermodynamic models are currently available, and others are in 
development and you can help improve them. 

For more information about our laboratory see the Greytak Chemisty Lab's [GitHub Pages site](https://greytak-chemistry-lab.github.io), or our group website.

## General Approach

The methods in this repo generally assume incremental titrations using an overfilled cell.

Currently, for each model, there is generally:

- a solving function that determines bound ligand concentration given 
current cell composition
- a wrapper function (called _delta_v.m) that takes in experiment 
parameters, and builds and returns a function handle that predicts 
experimental results for a given set of model parameters
- a planner script that produces and displays simulated results for a set 
of model parameters specified by the user, and saves those results to a 
.mat file with parameters and predicted results, and a .csv file with 
predicted results.
- a fitting script that loads experimental results (containing at least 
integrated heat and injected volume, exported from ITC instrument software, 
or possibly specialized thermogram analysis routines), or calculated 
results from one of the planners, plots them, and attempts to identify the 
model parameters that minimize error and plot the results in an informative 
way.

Our goal is that the “example_data” folder will contain, for each model:
- representative results saved from the planner demo (in a somewhat 
standardized pair of .mat and .csv file(s)) that can be loaded by the fitting 
demo
- representative experimental data (in a less standardized form, but which 
can be loaded by the fitting demo)

Functions live in the functions folder. They are not expected to change 
with each sample: only for updates to improve them, and that will be 
applicable to all work using the model. This folder should be added to your 
path (and will be if you add setup_abg(‘matlab-itc’) to your startup.m file 
or script).

Templates are provided for the planning and fitting scripts associated with 
each model. These will usually need to be changed for each sample/experiment 
you wish to analyze. You will probably want to make these changes not in 
your clone, but by copying the template to another local folder and 
renaming it for your particular data set. The demo versions of each script 
template are designed to work on the example data “out of the box”, which 
also creates the opportunity to improve the functionality of the planning 
and fitting templates by contributing changes to these “demo” templates.

## Usage of this repository

The "og" variation is the current development version of the project, that most 
people will use for day-to-day purposes, and to which people will contribute 
minor changes. Within it are the following 
subfolders:
-	**`functions`**: Matlab functions used by the project, will be added to 
user's path
-	**`templates`**: Templates for Matlab scripts; may call on custom 
functions. Will generally need to be modified for any particular data 
set
-	**`example_data`**: Contains representative data set(s) that can be loaded 
by the template scripts, or by functions or GUIs in test modes, to 
demonstrate the project and make sure things are working
-	**`resources`**: Selected additional info, currently including:
    - Maple workbooks solving equations relevant to several of the 
models
    - Links to TA instruments getting-started guides (to be added)
    - Published work: Supplementary information from several of our 
papers, which spells out some of the chemical and mathematical 
basis for the scripts and functions found in this repo.

## Existing planning & fitting models

-	single_site: Association to a single type of initially vacant 
identical, independent sites (Langmuir-Wiseman isotherm): Vary N, 
dH, K
	-	qd_fit_itc_single_site_demo.m
	-	Lb_single_site.m
	-	Lb_single_site_delta_v.m
	-	qd_plan_itc_single_site_demo.m
	-	qd_plan_itc_single_site_results.csv
	-	qd_plan_itc_single_site_results.mat
	-	This model is also available in NanoAnalyze; fits of 
	representative data should give very similar parameter values: however, our approach is able to accommodate replicate backgrounds and global fits of the same reaction conducted under various experimental conditions at the same temperature.

## Attribution and license

> The "Matlab Toolbox for Chemists" is a project of the Greytak Chemistry Lab – `github.com/greytak-chemistry-lab/mtc-abg-core`
>
> Copyright Andrew B Greytak with applicable rights reserved by the University of South Carolina. Email: `greytak@sc.edu`.
>
> This repository is shared via the GPLv3.0 license. See `LICENSE` file for details.
>
> Code in this repository arises in part from work supported by the National Science Foundation under Grants No. 2109064
> and 2404405. Any opinions, findings, and conclusions or recommendations expressed in this material are those of the
> author(s) and do not necessarily reflect the views of the National Science Foundation.


