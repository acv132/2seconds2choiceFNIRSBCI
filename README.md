
## Temporal Encoding for fNIRS-based BCI communication

The initial commit was made on **22.07.2023**

This repository contains scripts for analysis and figures of the paper **It takes two (seconds): Decreasing Encoding Time for Two-Choice FNIRS BCI Communication**.

Real-time analysis of encoded answers was performed using [TurboSatori](https://nirx.net/turbosatori).

Most figures were created using Python and Jupyter notebooks. Figure 6 was created using Matlab. All figures not included here were created manually.

### Citation
If you use this code or parts of it, please cite:

Vorreuther, A., Bastian, L., Benitez Andonegui, A., Evenblij, D., Riecke, L., Lührs, M., & Sorger, B. (2023). It takes two (seconds): decreasing encoding time for two-choice functional near-infrared spectroscopy brain–computer interface communication. Neurophotonics, 10(4), 045005-045005.
```
@article{10.1117/1.NPh.10.4.045005,
author = {Anna Vorreuther and Lisa Bastian and Amaia Benitez Andonegui and Danielle Evenblij and Lars Riecke and Michael L{\"u}hrs and Bettina Sorger},
title = {{It takes two (seconds): decreasing encoding time for two-choice functional near-infrared spectroscopy brain–computer interface communication}},
volume = {10},
journal = {Neurophotonics},
number = {4},
publisher = {SPIE},
pages = {045005},
keywords = {motor disability, “locked-in” syndrome, brain-based communication, brain–computer interface, fNIRS, mental imagery, online data analysis, Brain, Brain-machine interfaces, Human-machine interfaces, Neuroimaging, Binary data, Education and training, Sensors, Hemodynamics, Near infrared spectroscopy, Windows},
year = {2023},
doi = {10.1117/1.NPh.10.4.045005},
URL = {https://doi.org/10.1117/1.NPh.10.4.045005}
}
```

### Requirements
The code was written on a Windows system. Known and successfully tested minimum requirements are 

- Matlab (version 2020b) 
- [NeuroElf](https://github.com/neuroelf/neuroelf-matlab)
- [SPM12](https://www.fil.ion.ucl.ac.uk/spm/)
- in-house functions to load NIRx files onto Matlab that can be found here: https://github.com/AmaiaBA/TSI-Input-Ouput
- Python (version 3.9.7)
- see [requirements.txt](./requirements.txt)

### Setup

Check that all required toolboxes and software are installed and running. Make sure that all directories are existing and containing the required data. For help, refer to the respective website and documentation.

