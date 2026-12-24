# MORE-Q, Dataset for Molecular Olfactorial Receptor Eingineering by Quantum mechanics
# To create pandas dataframe，put HDF5 files and createDF.py in the same directory.
# By conducting following command, seperated dataframes for each component (see the manuscript) will be created with corresponding keys.

e.g. 

python createDF.py -ds 'G1_OM' # G1_OM dataframe will be output and G1_OM.csv will be generated

python createDF.py --h # for help

# 
# In total 11 .csv files can be created. 
# These keys are as follow: 
#          'G1_OM' : MORE-Q-G1, BOV properties
#          'G1_REC': MORE-Q-G1, Receptor properties
#          'G2_XTB_OM': MORE-Q-G2, isolated BOV properties by GFN2-xTB-D4
#          'G2_XTB_REC': MORE-Q-G2, isolated receptor properties by GFN2-xTB-D4 
#          'G2_XTB_DM': MORE-Q-G2, dimer properties by GFN2-xTB-D4 
#          'G2_XTB_ORCA_OM': MORE-Q-G2, isolated BOV properties by PBE-D3 only for the most energy-favorable configurations
#          'G2_XTB_ORCA_REC': MORE-Q-G2, isolated receptor properties by PBE-D3 only for the most energy-favorable configurations
#          'G2_XTB_ORCA_DM': MORE-Q-G2, isolated dimer properties by PBE-D3 only for the most energy-favorable configurations
#          'G3_VASP_CPLX': MORE-Q-G3, complex properties by PBE-D3
#          'G3_VASP_OM': MORE-Q-G3, isolated BOV properties by PBE-D3
#          'G3_VASP_REC': MORE-Q-G3, substrate properties by PBE-D3.

# Each dataframe's column starts with the receptor, BOV (dimer if has) numbers followed by the property keys 

# In the Geos.zip directory, initial 18 receptors on graphene and the 83,916 unclustered dimer configurations were prepared.

