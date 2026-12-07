# GROMACS H5MD Plugin for VMD 2.x (1.9.4)

University of Illinois Open Source License

The authors of the original VMD_H5MD plugin released it under GPL, so we needed to write a brand new one if we want to distribute it with VMD.


* Since H5MD is GPL_v3 I can't really redistribute the specification, but the GROMACS module is ok.
  * It is fine to write implementations for I/O H5MD :)
  * I wrote the .mdwn module files, but I credited to the authors of GROMACS source for H5MD I/O, after our Zoom Call. 
 
Reads H5MD trajectory files produced by GROMACS 2026.0+ with the gromacs and 
gromacs_topology module extension.
 
Author: Diego E. B. Gomes - Auburn University, Alabama, AL - USA 
E-mail: dgomes@auburn.edu 
Version: 1.1

# WARNING: 
This is a temporary location, plugin will be moved to VMD 2.0 plugin source tree when validated.

# WARNING 2:
The modules gromacs.mdwn and gromacs_topology.mdwn are not official GROMACS files, and certainly incomplete specifications. They're my interpretation of the GROMCAS 2026.0 source code and the h5md I had on my hands. 

# Residue numbers
VMD shows the residue numbers GROMACS uses, as in a `.gro` file: molecules with more than one residue (proteins) keep their topology numbers, and water, ions and other single-residue molecules are numbered on from the highest of those. GROMACS 2026.0 to 2026.3 store each residue number plus one in the file; the plugin corrects that, using the GROMACS version recorded in the file. GROMACS 2026.4 and later store them as they are.

# H5MD files without the GROMACS topology module (NAMD and others)
A file without `/h5md/modules/gromacs_topology` is read as a trajectory only, like a DCD file: the plugin gives no structure, so load one first (for NAMD, the PSF) and add the H5MD file to it:

```
mol new system.psf type psf waitfor all
mol addfile out.h5md type h5md_gromacs waitfor all
```

* The atoms are read from `/particles/system` if it has positions, otherwise from the first group under `/particles` that has them (for example the group of a NAMD selection file). The group used is printed when it is read.
* Lengths and velocities are converted to Angstrom from the `unit` attribute (`nm` for GROMACS, `Angstrom` and `Angstrom ps-1` for NAMD; a missing unit is taken as nm).
* Values stored as float16, float32 or float64, and with HDF5 filters such as scale-offset or gzip, are converted to float on reading.
* The box is read from `box/edges/value` for every frame, or from a fixed `box/edges` ([3] or [3][3]).
* The number of atoms in the structure must equal the number in the file; load the matching structure for a selection file.
* Forces are not read.

# Plugin build instructions tested for MacOSX Sequoia 15.7.3

#  Build Dependencies                                                                                                                                                                                          
  Essential:                                                                                            
  1. C Compiler: gcc or clang                                                                           
  2. HDF5 Library: Version 1.10.0 or newer                                                              
    - Required headers: hdf5.h                                                                          
    - Required libraries: libhdf5, libz (zlib for compression)                                          
  3. VMD Plugin Headers: From VMD installation                                                          
    - Specifically needs: molfile_plugin.h                                                              
    - Typically located at: $VMD_DIR/plugins/include/                                                   
                                                                                                        ## Platform-Specific Requirements                                                                        
  macOS:                                                                                                
  brew install hdf5                                                                                     
                                                                                                        
  Linux (Ubuntu/Debian):                                                                                
  sudo apt-get install libhdf5-dev                                                                      
                                                                                                        
  Linux (RedHat/CentOS):                                                                                
  sudo yum install hdf5-devel                                                                           
                                                                                                        
  Build Configuration                                                                                   
                                                                                                        
  The Makefile (Makefile.h5md_gromacs) handles:                                                         
  - Compiler flags: -O2 -fPIC -Wall -Wextra                                                             
  - Include paths: VMD plugin headers and HDF5 headers                                                  
  - Linker flags:                                                                                       
    - macOS: -bundle -Wl,-undefined,dynamic_lookup                                                      
    - Linux: -shared                                                                                    
  - Libraries: -lhdf5 -lz                                                                               
                                                                                                        
# Quick Start                                                                                           

```
# Export VMD_DIR to point to VMD source code (1.9.4 or 2.0a9)
export VMD_DIR=/Users/deb0054/gitlab/vmd2prototype/vmd/
                                                                                                        
# Check configuration                                                                                 
make -f Makefile.h5md_gromacs config                                                                  
                                                                                                        
# Build                                                                                               
make -f Makefile.h5md_gromacs                                                                         

# Open VMD
vmd

# Load the plugin (Terminal or TkConsole)
vmd_plugin_scandirectory REPLACE_BY_PLUGIN_FOLDER h5mdplugin_gromacs.so

# Load a molecule
mol new equil.h5md type h5md_gromacs
```
