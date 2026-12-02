# PathwayAnalyser

[![Paper](https://img.shields.io/badge/Nature_Precedings-10.1038%2Fnpre.2008.1868.1-2ea44f)](https://doi.org/10.1038/npre.2008.1868.1) [![Project page](https://img.shields.io/badge/Project_page-ramanlab.github.io-ee2128)](https://ramanlab.github.io/software/pathwayanalyser/) [![License: GPL v2+](https://img.shields.io/badge/License-GPL_v2%2B-blue.svg)](COPYING) ![Status: legacy](https://img.shields.io/badge/status-legacy%2C_unmaintained-lightgrey)

PathwayAnalyser is a command-line tool for the constraint-based analysis of metabolic pathways,
written in C++ by Karthik Raman in 2006 during his PhD at the Indian Institute of Science
(with Nagasuma Chandra). It performs:

- **Flux balance analysis (FBA)**, using the open-source GNU Linear Programming Kit (GLPK), with a
  comprehensive **gene-deletion report** for an SBML model and objective function
- **Minimisation of metabolic adjustment (MoMA)**, using the OOQP quadratic programming library,
  to predict how a mutant redistributes its fluxes

> **Legacy software.** This code dates from 2006–2008 and is no longer maintained. It is kept for the
> record and for reproducibility. For new work, use the
> [COBRA Toolbox](https://opencobra.github.io/cobratoolbox/) or
> [COBRApy](https://opencobra.github.io/cobrapy/), which cover FBA, MoMA and deletion analysis.

## Contents

| Path | What it is |
|---|---|
| `src/PA_FBA.C` | FBA with gene-deletion analysis (`PA_FBA`) |
| `src/PA_MoMA.C`, `src/PA_MoMA_noobj.C` | MoMA (`PA_MoMA`) |
| `src/getStoichiometricMatrix.cpp` | Writes out the stoichiometric matrix of an SBML model (`getStoich`) |
| `src/sp_linprog.C` | Sparse linear-programming wrapper around GLPK |
| `src/Makefile`, `install.sh` | Build files |
| `SBML-files/MAP-examples/` | Two example models of the *Mycobacterium tuberculosis* mycolic acid pathway (MAP) |
| `bin/` | Binaries compiled in 2006–2008; unlikely to run on current systems |

## Input files

A model is a set of files that share a name:

| File | Contents |
|---|---|
| `<model>.sbml` | The metabolic model in SBML |
| `<model>.lb`, `<model>.ub` | Lower and upper flux bounds, one value per reaction |
| `<model>.objfn` | Objective function: reaction index and coefficient per line |

## Usage

```bash
PA_FBA  -f SBML-files/MAP-examples/MAP-c1    # FBA + gene deletions
PA_MoMA -f SBML-files/MAP-examples/MAP-c1    # MoMA
getStoich SBML-files/MAP-examples/MAP-c1.sbml
```

`-f` takes the model name **without** extension, and `-h` prints help. `PA_FBA` writes
`<model>.FBA.delReport` (the gene-deletion report), `<model>.FBA.flux` and `<model>.FBA.log`.

## Building

It needs GLPK, libSBML, Xerces-C and, for MoMA, OOQP (with the MA27 solver), BLAS and a Fortran
runtime. Edit the library and include paths at the top of `src/Makefile`, then run:

```bash
cd src && make
```

**Known issue:** `install.sh` reads paths into variables such as `sbml_incl_dir` and `installdir`,
but compiles with differently named ones (`$sbml_inc_dir`, `$install_dir`), so it does not work as
written. Use the Makefile instead.

## Citation

If you use PathwayAnalyser in your work, please cite:

> Karthik Raman, Nagasuma Chandra (2008). PathwayAnalyser: A Systems Biology Tool for Flux Analysis of Metabolic Pathways. *Nature Precedings*. [doi:10.1038/npre.2008.1868.1](https://doi.org/10.1038/npre.2008.1868.1)

```bibtex
@article{Raman2008PathwayAnalyser,
  author  = {Karthik Raman and Nagasuma Chandra},
  title   = {PathwayAnalyser: A Systems Biology Tool for Flux Analysis of Metabolic Pathways},
  journal = {Nature Precedings},
  year    = {2008},
  doi     = {10.1038/npre.2008.1868.1}
}
```

## Learn more

- **Project page:** [ramanlab.github.io/software/pathwayanalyser](https://ramanlab.github.io/software/pathwayanalyser/): an overview, how others have used it, and related publications
- **Original SourceForge project:** https://sourceforge.net/projects/pathwayanalyser/
- **Lab:** [Computational Systems Biology Lab, IIT Madras](https://ramanlab.github.io/)

The original project page is on SourceForge: https://sourceforge.net/projects/pathwayanalyser/

## License

The PathwayAnalyser programs are released under the GNU General Public License, version 2 or (at
your option) any later version; see [COPYING](COPYING). `src/getStoichiometricMatrix.cpp` is based
on libSBML example code and carries the GNU Lesser General Public License 2.1 notice in its header.
