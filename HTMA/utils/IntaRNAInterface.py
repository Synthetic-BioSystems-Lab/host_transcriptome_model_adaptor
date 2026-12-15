import subprocess
import pandas as pd

# Uses IntaRNA to calculate binding energy through command line
def get_binding_energy(query_path, target_path):

    command = ['IntaRNA', '-q', query_path, '-t', target_path, "--outMode=C",
                    "--out=outputs/temp_interfering_RNA.csv", '--seedBP=6']

    subprocess.run(command)

    df = pd.read_csv("outputs/temp_interfering_RNA.csv", sep=';')

    return df