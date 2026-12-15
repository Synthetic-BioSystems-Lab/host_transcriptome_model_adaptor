# import sys
# import os

# PROJECT_ROOT = os.path.abspath("")
# sys.path.append(PROJECT_ROOT) 

# print(str(sys.path))

import libsbml
from biocrnpyler.utils.sbmlutil import add_species
from ..utils import get_binding_energy

class TooManyFilesError(ValueError):
    pass

class model():
    def __init__(self, name, sbml_file=None, sbol_file=None):
        self.name = name

        # Check file type
        if sbml_file is None and sbol_file is None:
            raise FileNotFoundError('SBML or SBOL file needed in argument.')
        if sbml_file is not None and sbol_file is not None:
            raise TooManyFilesError("Choose either sbml or sbol file.")
        elif sbml_file is not None:
            self.xml_file = sbml_file
        elif sbol_file is not None:
            self.xml_file = sbol_file

        reader = libsbml.SBMLReader()
        document = reader.readSBML(self.xml_file)
        model = document.getModel()

        for species in model.getListOfSpecies():
            print(species)

        print('\n\n')

        add_species(model, model.getCompartment('default'), 'rna_i', 'rna_i')

        for species in model.getListOfSpecies():
            print(species)

        print('\n\n')

        print(f"Loaded Model: {model.getName()}")

        writer = libsbml.SBMLWriter()
        success = writer.writeSBML(document, 'outputs/xmls/crn_model_ctRSD_modified.xml')

# ## Add interfering RNA
# # defines kr based on thermo model
# def infer_kr(delta_g, kf, Gibbs=True, T=310, rna_0=1000):
    
#     R = 8.314

#     if Gibbs:
#         Ks = np.exp((-delta_g*4184)/(R*T))
#     else:
#         Ks = ( np.exp(-0.8*((delta_g) + 10)) ) / rna_0

#     return kf / Ks
# # rate constants
# kf = 1e6

# ## RNA Interferer
# rna_i = Species('rna_i', compartment=default_compartment)
# complex_rna = Complex([rna_i, CRN_0.species[1]], compartment=default_compartment)
# rxn_i = Reaction.from_massaction([rna_i, CRN_0.species[1]], [complex_rna],
#                                  k_forward=kf,
#                                  k_reverse=infer_kr(-10, kf, Gibbs=True))