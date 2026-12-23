Overview
-------------
This is the data and script that reproduces the results of the paper:
Kato et al., PNAS 2022, Spatiotemporal dynamics of odor representations in the human brain revealed by EEG decoding.
As the results of each analysis that are needed for other analysis are also contained in this folder, 
each sub-section of the script can be run independently (e.g., you can plot OERP waveforms or GFPs without executing preprocessing). 

Prerequisites
-------------
- Matlab R2021b

- EEGLAB and its plug-ins (MARA and PREP) for preprocessing	
EEGLAB: https://sccn.ucsd.edu/eeglab/index.php
MARA: https://irenne.github.io/artifacts/
PREP: http://vislab.github.io/EEG-Clean-Tools/

- Free, open-source MATLAB code: “bonf_holm” and “fdr_bh” for statistical test
bonf_holm: https://jp.mathworks.com/matlabcentral/fileexchange/28303-bonferroni-holm-correction-for-multiple-comparisons
fdr_bh: https://jp.mathworks.com/matlabcentral/fileexchange/27418-fdr_bh

- open MATLAB code: “ridgemulti.m” for pairwise decoding
https://osf.io/ea2jc/

-spm12 for “FigureS6_define_POA.m”
https://www.fil.ion.ucl.ac.uk/spm/software/spm12/

-Python 3.9.2 for “FigureS5_multiclass_decoding.m”

Script
-------------
-The folder “Script” contains MATLAB codes that were used for analyses. Note that, as random numbers were used in the decoding and tRSA, the results slightly change every time. 
The custom-written functions that were called by these scripts are in the “Script>Function”.

Raw data
-------------
-The folder “RawData” contains raw EEG data in Biosemi Data Format (BDF), and text files that contain trial number, odor number, pleasantness ratings obtained during EEG measurements, and reaction times of pleasantness ratings.

-The folder “ProcData>Perception>RawData” contains results of perceptual ratings 
(intensity rating, pleasantness rating during EEG measurements, quality rating, similarity rating, trigeminal test score, unipolar pleasantness and unipolar unpleasantness).

