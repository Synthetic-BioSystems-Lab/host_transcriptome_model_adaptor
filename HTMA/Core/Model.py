# import sys
# import os

# PROJECT_ROOT = os.path.abspath("")
# sys.path.append(PROJECT_ROOT) 

# print(str(sys.path))

import libsbml
import numpy as np
from biocrnpyler.utils.sbmlutil import add_all_species
from biocrnpyler import *
from ..utils import get_binding_energy

# defines kr based on thermo model
def infer_kr(delta_g, kf, Gibbs=True, T=310, rna_0=1000):
    
    R = 8.314

    if Gibbs:
        Ks = np.exp((-delta_g*4184)/(R*T))
    else:
        Ks = ( np.exp(-0.8*((delta_g) + 10)) ) / rna_0

    return kf / Ks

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

    def add_interference(self, default_compartment, transcriptome_path, query_path, kf=1e6):

        self.intrxns = get_binding_energy(query_path, transcriptome_path)

        transcriptome_species = []
        transcriptome_complexes = []
        transcriptome_intrxn_rxns = []
        id1_lst = []
        
        for intrxn in self.intrxns.index:

            current_transcriptome_species = Species(self.intrxns['id1'][intrxn], compartment=default_compartment)
            current_circuit_species = Species(self.intrxns['id2'][intrxn], compartment=default_compartment)

            if self.intrxns['id1'][intrxn] not in id1_lst:
                id1_lst.append(self.intrxns['id1'][intrxn])
                transcriptome_species.append(current_transcriptome_species)
            transcriptome_complexes.append(Species(self.intrxns['id1'][intrxn] + '_' + self.intrxns['id2'][intrxn], compartment=default_compartment))
            transcriptome_intrxn_rxns.append(Reaction.from_massaction([current_transcriptome_species, current_circuit_species], [transcriptome_complexes[intrxn]],
                                k_forward=kf,
                                k_reverse=infer_kr(self.intrxns['E'][intrxn], kf, Gibbs=True)))

        # adding new rxns to SBML
        reader = libsbml.SBMLReader()
        document = reader.readSBML(self.xml_file)
        model = document.getModel()

        print('Species and Reactions\n')

        for species in model.getListOfSpecies():
            print(species)

        for reaction in model.getListOfReactions():
                    print(reaction)

        print('\nSpecies and Reactions Modified\n')

        add_all_species(model, transcriptome_species, {})

        add_all_reactions(model, transcriptome_intrxn_rxns)

        for species in model.getListOfSpecies():
            print(species)

        for reaction in model.getListOfReactions():
                            print(reaction)

        print('\n\n')

        print(f"Loaded Model: {model.getName()}")

        writer = libsbml.SBMLWriter()
        success = writer.writeSBML(document, 'outputs/xmls/crn_model_ctRSD_modified.xml')

    def view_interxns(self):
          pass
    
    