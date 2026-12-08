# matlab toolbox for chemists: Greytak research group: TEMPLATE FOR ADDITIONAL PUBLIC MODULES

This repository is a template for publicly shared extensions to the Greytak lab's "matlab toolbox for chemists" (mtc). Repos made using this template are designed to work alongside "mtc-abg-core" and various other "mtc" toolboxes, such as "mtc-abs-emis" for (primarily UV-vis and PL) spectroscopy.

See also our "Matlab chemist's tutorial", which is meant as an introduction to Matlab and does not depend on the custom functions in the mtc.

For more information about our laboratory see the Greytak Chemisty Lab's [GitHub Pages site](https://greytak-chemistry-lab.github.io), or our group website.

## Our approach to toolbox layout

Each toolbox repo will contain one or more subfolders with **variations** of the toolbox itself (explained more below). One such folder is the "original" variation, "og". A user should only be using one variation at a time.

Within each such variation, the following folders should exist:

- **example_data** (example data sets to try out the program: each data set in a subfolder, usually)
- **functions** (programs that can be called: will be added to path)
- **templates** (scripts and setup: these may be simple, demonstrating the behavior of the functions, or complex, loading data and generating a series of figures etc, but it's expected that they would be sample dependent and the user would copy them outside of the repository to modify for analysis of real data on specific samples)
- **resources** (optional: non-code with background info, math derivations in Maple, etc)

Each variation should also include a README at its root level explaining what it does. The entire repo should also have a README at its root level (like this one) explaining the purpose of the toolbox, and referring to this one for a basic explanation of toolbox and repository layout.

## Our approach to git repositories

See our approach to git repositories as laid out in the README.md for [mtc-abg-core](https://github.com/Greytak-Chemistry-Lab/mtc-abg-core).

Folders will be named (within the repo) as: "variation-version" or just "variation" for the current version of each variation.

Example layout: (for our "matlab toolbox for chemists" core repo)

mtc-new-module/og ... variation as it was set up, current version (included in template)
mtc-new-module/og-0.1 ... variation as it was set up, version in known working order (does not actually exist)
mtc-new-module/fancy ... a variation with some improvements after bringing to Github (does not actually exist)
mtc-new-module/fancy-1.0 ... a tagged "version" of fancy that will be reasonably static except for bug fixes

## Attribution and license

> The "Matlab Toolbox for Chemists" is a project of the Greytak Chemistry Lab – `github.com/greytak-chemistry-lab/mtc-abg-core`
>
> Copyright Andrew B Greytak with applicable rights reserved by the University of South Carolina. Email: `greytak@sc.edu`.
>
> This repository is shared via the GPLv3.0 license. See `LICENSE` file for details.


