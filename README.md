# Flexible and Robust Bayesian Information Borrowing in Clinical Trials with Longitudinal Outcomes

Code accompanying the paper:

> **Flexible and Robust Bayesian Information Borrowing in Clinical Trials with Longitudinal Outcomes**  
> David Jesse, Diane Uschner, Markus C. Elze, Tim Friede, Francois Mercier  
> *arXiv preprint*: [arXiv:XXXX.XXXXX](https://arxiv.org/abs/XXXX.XXXXX)

This code was developed by David Jesse as part of a PhD project at the University of Göttingen and F. Hoffmann-La Roche AG.
It accompanies a publication titled "Flexible and Robust Bayesian Information Borrowing in Clinical Trials with Longitudinal Outcomes" that is currently in review.
This work was co-funded by the European Union’s Horizon Europe Framework programme under grant agreement 101136365 (INVENTS), co-funded by the Swiss State Secretariat for Education, Research and Innovation (SERI) and co-funded by the UKRI Innovative UK under their Horizon Europe Guarantee scheme.
The code is the responsibility of the authors and not necessarily endorsed by the institutions mentioned.
The code is provided "as is", without warranty of any kind, express or implied, including but not limited to the warranties of merchantability, fitness for a particular purpose and noninfringement.


## Tech Stack

- **R** (>= 4.5.0)
- **CmdStan** 2.37.0 (via the `cmdstanr` R package)
- **renv** for package management — run `renv::restore()` to install all R package dependencies at the recorded versions

## Repository Structure

```
R/
  models/       # Bayesian spline-based cLDA models and associated utilities
  simfuns/      # Simulation infrastructure (data generation, algorithms, metrics, scenarios)
  misc/         # Miscellaneous functions
simulation/     # Files/scripts for running simulations on HPC cluster
reports/        # Scripts producing (some of the) figures and tables for the paper
```


## License

GPL (>= 3) — see [LICENSE.md](LICENSE.md).
