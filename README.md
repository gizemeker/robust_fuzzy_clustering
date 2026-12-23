## Algorithm and code attribution

This project builds on published fuzzy clustering methods and includes code developed by the project authors.

### GEPFCM and GEPFCM-NC

This project builds on the Generalized Entropy-based Possibilistic Fuzzy C-Means (GEPFCM) method and reuses portions of the MATLAB implementation provided by Salar Askari Lasaki. The reused code is available under the CC0 1.0 Universal dedication. GEPFCM-NC was implemented by Gizem Eker and Dr Haydar Demirhan by adjusting GEPFCM code; replacing FCM with FCM-NC. The relationship between the reused GEPFCM components and GEPFCM-NC is described in a paper by Eker et al., currently under peer review.

The original GEPFCM code, examples and usage guidance are available from the [Mendeley Data record](https://data.mendeley.com/datasets/n5fvhc59fr).

If you use GEPFCM or GEPFCM-NC, please cite:

    @article{Askari2017,
      title     = {Generalized entropy based possibilistic fuzzy c-means for clustering noisy data and its convergence proof},
      author    = {Askari, S. and Montazerin, N. and Zarandi, M. H. Fazel and Hakimi, E.},
      journal   = {Neurocomputing},
      volume    = {219},
      pages     = {186--202},
      year      = {2017},
      month     = jan,
      publisher = {Elsevier},
      doi       = {10.1016/J.NEUCOM.2016.09.025},
      issn      = {0925-2312}
    }

### IPFCM and IPFCM-NC

This repository includes an independent implementation of the Improved Possibilistic Fuzzy C-Means (IPFCM) algorithm, based on the method described by Saberi et al. The gradient-ascent implementation (IPFCM) and IPFCM-NC component were developed by Gizem Eker and Dr Haydar Demirhan. This implementation is not copied from the original authors’ source code.

If you use IPFCM or IPFCM-NC, please cite:

    @article{Saberi2022,
      author    = {Saberi, Hossein and Sharbati, Reza and Farzanegan, Behzad},
      title     = {A gradient ascent algorithm based on possibilistic fuzzy C-Means for clustering noisy data},
      journal   = {Expert Systems with Applications},
      volume    = {191},
      year      = {2022},
      month     = apr,
      publisher = {Elsevier Ltd},
      doi       = {10.1016/j.eswa.2021.116153},
      issn      = {0957-4174}
    }

### MATLAB dependency and `fkmnoise`

The `fkmnoise` implementation in this project has been modified by the project authors and depends on functions from MATLAB’s Fuzzy Logic Toolbox, including `fcm`. Because of this dependency and the applicable MATLAB licensing restrictions, the `fkmnoise` implementation is not included in this repository. Users who need it must obtain MATLAB and the required toolbox under their own licence and create their own implementation of fkmnoise function. 

## PENGUINS DATA 

Please cite the authors if you are using the penguins data:

@Manual{horst2020palmerpenguins,
  title  = {palmerpenguins},
  author = {Horst, Allison and Hill, Alison and Gorman, Kristen},
  year   = {2020},
  doi    = {10.5281/zenodo.3960218}
}

Code provided to create artificial outliers for this toy dataset.
