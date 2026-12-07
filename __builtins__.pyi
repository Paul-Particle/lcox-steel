# Snakemake runs each rule's script with a `snakemake` object in its globals.
# Pyright and Pylance read this file to know that name and its type.
from snakemake.script import Snakemake

snakemake: Snakemake
