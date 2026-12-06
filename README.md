# Molecular-viewer
Python based molecular viewer, taking in SMILES input and decoding before using OpenGL to display molecule in 3d

-currently still in progress

the viewer will display correct bond angles and bond lengths in 3d space, as well as correctly displaying molecular branches and rings as described by SMILES input. additionally the type of bond (e.g. single, double, triple) will be represented visually. furthermore dihedral/torsion angles will be taken into account, via a molecular mechanics force field energy minimisation program that will utilise gradient decent, this will additionally refine the initial bond angles and bond lengths and overall geometry by trying to minimize total molecular potential energy through gradient decent, additionally taking into account (electronegativity and Van der Waals to produce an optimised shape). it is also planned to include interactive features, taking advantage of ray casting to identify and provide ample information about each atoms local geometry/orientation and why it is such in the molecule, as well as additional information about that element in general, and of course information about the molecule itself will be provided.
