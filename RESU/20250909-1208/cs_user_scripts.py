#!/usr/bin/env python

#-------------------------------------------------------------------------------

# This file is part of Code_Saturne, a general-purpose CFD tool.
#
# Copyright (C) 1998-2017 EDF S.A.
#
# This program is free software; you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation; either version 2 of the License, or (at your option) any later
# version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
# Street, Fifth Floor, Boston, MA 02110-1301, USA.

#-------------------------------------------------------------------------------

import os
import cs_script

#===============================================================================
# Local functions
#===============================================================================

def domain_auto_restart(domain, n_add):
    """
    Select latest valid checkpoint for restart, and
    create control_file to add n_add time steps.
    """

    from cs_exec_environment import get_command_output

    results_dir = os.path.abspath(os.path.join(self.result_dir, '..'))
    results = os.listdir(results_dir)
    results.sort(reverse=True)
    for r in results:
        m = os.path.join(results_dir, r, 'checkpoint', 'main')
        if os.path.isfile(m):
            try:
                cmd = self.package.get_io_dump()
                cmd += ' --section nbre_pas_de_temps --extract ' + m
                res = get_command_output(cmd)
                n_steps = int(get_command_output(cmd))
            except Exception:
                print('checkpoint of result: ' + r + ' does not seem usable')
                continue
            info_line = 'Restart from iterations ' + str(n_steps)
            n_steps += n_add
            info_line += ' to ' + str(n_steps)
            print(info_line)
            f = open(os.path.join(self.exec_dir, 'control_file'), 'w')
            l = ['#Target number of time steps, determined by script\n',
                 str(n_steps)]
            f.writelines(l)
            f.close()
            domain.restart_input = os.path.join('RESU',
                                                r,
                                                'checkpoint')
            print('using ' + domain.restart_input)
            break

    return

#===============================================================================
# Defining parameters for a calculation domain
#===============================================================================

def domain_prepare_data_add(domain):
    """
    Additional steps to prepare data
    (called in data preparation stage, between copy of files
    in DATA and copy of link of restart files as defined by domain).
    """

    # Example: select latest valid checkpoint file for restart

    if False:
        domain_auto_restart(domain, 200)

    return

#-------------------------------------------------------------------------------

def domain_copy_results_add(domain):
    """
    Additional steps to copy results or cleanup execution directory
    (called at beginning of data copy stage).
    """

    # Example: clean some temporary files

    if False:
        import fnmatch
        dir_files = os.listdir(self.exec_dir)
        tmp_files = (fnmatch.filter(dir_files, '*.tmp')
                     + fnmatch.filter(dir_files, '*.fort'))
        for f in tmp_files:
            os.remove(os.path.join(self.exec_dir, f))

    return

def add_package(domain,libdir,libname,incdir):
    domain.compile_libs += ' -L%s -Wl,-rpath,%s -l%s ' % (libdir,libdir,libname)
    domain.compile_cxxflags += '-I%s' % incdir

#-------------------------------------------------------------------------------

def define_domain_parameters(domain):
    """
    Define domain execution parameters.
    """

    # Read parameters file
    # (already done just prior to this stage when
    # running script with --param option)

    if False:
        domain.read_parameter_file('param2.xml')

    # Reusing output from previous runs
    #----------------------------------

    # To use the output of a previous Preprocessor (mesh import) run, set:
    #   domain.mesh_input = 'RESU/<run_id>/mesh_input'

    # To use the mesh output of a previous solver run, set:
    #   domain.mesh_input = 'RESU/<run_id>/mesh_output'

    # To reuse a previous partitioning, set:
    #   domain.partition_input = 'RESU/<run_id>/partition'

    # To continue a calculation from a previous checkpoint, set:
    #  domain.restart_input = 'RESU/<run_id>/checkpoint'

    if domain.param == None:
        domain.mesh_input = None
        domain.partition_input = None
        domain.restart_input = None

    # Defining meshes to import (only if domain.mesh_input = None)
    #-------------------------------------------------------------

    # A case-specific mesh directory can be defined through domain.mesh_dir.

    if domain.param == None:
        domain.mesh_dir = None

    # Mesh names can be given as absolute path names; otherwise, file are
    # searched in the following directories, in the order:
    #   - the   case mesh database directory, domain.mesh_dir (if defined)
    #   - the  study mesh database directory, ../MESH directory (if present)
    #   - the   user mesh database directory, see ~/.code_saturne.cfg
    #   - the global mesh database directory, see $prefix/etc/code_saturne.cfg

    # Meshes should be defined as a list of strings defining mesh
    # file names. If preprocessor options must be used for some meshes,
    # a tuple containing a file name followed by additional options
    # may be used instead of a simple file name, for example:
    #   domain.meshes = ['part1.des',
    #                    ('part2_med', '--format', 'med',
    #                     '--num', '2', '--reorient'),
    #                    '~/meshdatabase/part3.unv']

    if domain.param == None:
        domain.meshes = None

    # Logging arguments
    #------------------

    # Command-line arguments useful for logging, or determining the calculation
    # type may be defined here, for example:
    #   domain.logging_args = '--logp 1'

    if domain.param == None:
        domain.logging_args = None

    # Solver options
    #---------------

    # Running the solver may be deactivated by setting
    #   domain.exec_solver = False

    # The type of run may be determined using domain.solver_args.
    # For example:
    #   domain.solver_args = '--quality'
    # allows activation of elementary mesh quality criteria output, while:
    #   domain.solver_args = '--benchmark'
    # allows running  basic linear algebra operation benchmarks.
    # To run the solver's preprocessing stage only (mesh joining, smoothing,
    # and other modifications), use:
    #   domain.solver_args = '--preprocess'

    if domain.param == None:
        domain.exec_solver = True
        domain.solver_args = None

    # Compile and build options
    #--------------------------

    # Additionnal compiler flags may be passed to the C, C++, or Fortran
    # compilers, and libraries may be added, in case linking of user
    # subroutines against external libraries is needed.

    # Note that compiler flags will be added before the default flags;
    # this helps ensure added search paths have priority, but also implies
    # that user optimization options may be superceded by the default ones.

    print(cs_script.__file__)
    hostname = os.environ['HOSTNAME']
    user = os.environ['USER']    
    if 'SLURM_CLUSTER_NAME' in os.environ:
        hostname = os.environ['SLURM_CLUSTER_NAME']
    print("cs_user_scripts: hostname %s" % hostname)
    ## usfdir = os.environ['HOME'] + "/JONY/petscfem-cases/code-saturne/userfunsopt"
    ## The problem with ths is if we want to run from another dir (for instance petscfem-cases-cpy)
    ## so that it's better to use a relative dir
    ## usfdir = os.environ['HOME'] + "/PETSC/petscfem-cases/code-saturne/userfunsopt"
    ## Use a relative dir
    ## usfdir = os.environ['HOME'] + "/PETSC/petscfem-cases-cpy/code-saturne/userfunsopt"
    usfdir = "/home/finzeo/Programs/petscfem-cases/code-saturne/userfunsopt/"
    pfpkgdir =  os.environ['HOME'] + "/PETSC/petscfem-packages"
    udlibdir = os.getcwd() + "/../libopt"
    print("udlibdir %s" % udlibdir)
    ## cxxfopt = ' -O0 -g3 -ggdb '
    cxxfopt = ' -O2 -funroll-loops '
    if hostname == "urubu" and user=='marcela':
        usfdir =  os.environ['HOME'] + "/petscfem-cases/code-saturne/userfunsopt"
        pfpkgdir =  '/share/storage/pub/mstorti/petscfem-packages'
    
    jsonlib = ' -ljsoncpp'
    if hostname == "coyote":
       jsonlib = ' -L/usr/local/jsoncpp/1.8.4/lib64 -ljsoncpp'

    domain.compile_cxxflags =                                  \
        '-Wno-unused-parameter -Wno-float-equal %s ' % cxxfopt \
        + '-std=c++14 -I%s/include ' % usfdir                  \
        + '-I%s/include ' % udlibdir                  \
        + '-I%s/include ' % pfpkgdir
    #domain.compile_libs = '-L%s/lib -luserfuns -L%s/lib -luserdata -L%s/lib -lANN -lz -lstdc++ %s -lfmt ' \
    domain.compile_libs = '-L%s/lib -luserfuns -L%s/lib -lANN -lz -lstdc++ %s -lfmt ' \
       % (usfdir,pfpkgdir,jsonlib)
    if hostname=="pirayu":
        print("Using config for pirayu")
        jsonlib = "/home/pub/mstorti/jsoncpp"
        ## This is the new config for Pirayu, copied from config from Urubu(w/pub dir)
        pub = '/home/pub/mstorti'
        ## WARNING: pfpkgdir is set here bur used above!
        pfpkgdir =  pub + '/petscfem-packages'
        petsc_dir = pub + '/petsc-3.2-p7'
        petsc_arch = 'linux-gnu-O'
        print("using pirayu config, pfpkgdir %s" % pfpkgdir)
        ## print("using petsc_dir %s" % petsc_dir)
        ## domain.compile_cxxflags = cxxflags + ' -I%s/include -I%s/include ' % (usfdir,pfpkgdir)
        domain.compile_cxxflags = ' -I%s/include -I%s/include ' % (usfdir,pfpkgdir)
        domain.compile_libs = '-L%s/lib -luserfuns -L%s/lib -lANN -lz -lstdc++ ' % (usfdir,pfpkgdir)
        domain.compile_cxxflags += ' -I%s/include ' % udlibdir 
        #domain.compile_libs += ' -L%s/lib -luserdata' % udlibdir 
        domain.compile_cxxflags += ' -I%s/include ' % jsonlib
        domain.compile_libs += ' -L%s/lib64 -ljsoncpp ' % jsonlib
        domain.compile_cxxflags += " -I/home/pub/mstorti/hdf5-1814/include -I/share/apps/easybuild/software/Eigen/3.3.9-GCCcore-10.3.0/include"
        domain.compile_libs += ' -L/home/pub/mstorti/hdf5-1814/lib -Wl,-rpath,/home/pub/mstorti/hdf5-1814/lib '
        domain.compile_cxxflags += ' -I%s/include -I%s/%s/include ' % (petsc_dir,petsc_dir,petsc_arch)
        domain.compile_libs += ' -L%s/%s/lib -lpetsc ' % (petsc_dir,petsc_arch)
        domain.compile_libs += ' -lX11 -lpthread -lflexiblas -lz -lm -ldl -lmpi_usempif08 -lmpi_usempi_ignore_tkr -lmpi_mpifh '
        ## Add FMT library
        add_package(domain,pub+'/fmtlib/lib64','fmt',pub+'/fmtlib/include')
        # print("include %s" % domain.compile_cxxflags)
        # print("libs %s" % domain.compile_libs)
    elif hostname == "seshat":
        petsc_dir = '/home/mstorti/PETSC/petsc-3.2-p7'
        petsc_arch = 'linux-gnu-O'
        domain.compile_cxxflags += ' -I/share/storage/mstorti/SOFT/hdf5-1814/include -I/share/apps/easybuild/software/Eigen/3.3.7/include '
        domain.compile_libs += ' -L/home/mstorti/SOFT/hdf5-1814/lib'
        domain.compile_cxxflags += ' -I%s/include -I%s/%s/include ' % (petsc_dir,petsc_dir,petsc_arch)
        domain.compile_libs += ' -L%s/%s/lib -lpetsc ' % (petsc_dir,petsc_arch)
        domain.compile_libs += ' -lX11 -lpthread -llapack -lblas -lz -lm -ldl -lmpi '
        domain.compile_cxxflags += ' -I/home/mstorti/SOFT/jsoncpp/include '
        domain.compile_libs += ' -L/home/mstorti/SOFT/jsoncpp/build/src/lib_json -ljsoncpp '
    elif hostname == "coyote":
        domain.compile_cxxflags += ' -I/usr/local/jsoncpp/1.8.4/include -I/usr/local/eigen/3.3.5/include/eigen3'
    elif hostname == "galileo":
        petsc_dir = '/home/mstorti/PETSC/petsc-3.2-p7'
        petsc_arch = 'arch-linux2-c-debug'
        domain.compile_cxxflags += ' -I/usr/include/eigen3 -I/home/mstorti/SOFT/hdf5-1814/include '
        domain.compile_cxxflags += ' -I%s/include -I%s/%s/include ' % (petsc_dir,petsc_dir,petsc_arch)
        domain.compile_libs += ' -L%s/%s/lib -lpetsc ' % (petsc_dir,petsc_arch)
        domain.compile_libs += ' /usr/lib64/libX11.so.6 '  \
          + ' /usr/lib64/mpich/lib/libmpifort.so'       \
          + ' /usr/lib64/liblapack.so'                  \
          + ' /usr/lib64/libblas.so'                    
        domain.compile_libs += ' -L/home/mstorti/SOFT/hdf5-1814/lib -Wl,-rpath,/home/mstorti/SOFT/hdf5-1814/lib '    \
            + ' -lhdf5_fortran -lhdf5 -lhdf5_cpp '
        domain.compile_fcflags = ' -fPIC '
    elif hostname == "urubu":
        petsc_dir = '/home/mstorti/PETSC/petsc-3.2-p7'
        hdf5 = '/home/mstorti/SOFT/hdf5-1814'
        if user=='marcela':
            pub = '/share/storage/pub/mstorti'
            petsc_dir = pub + '/petsc-3.2-p7'
            hdf5 = pub + '/hdf5-1814'
        pub = "/share/storage/pub/mstorti"
        petsc_arch = 'linux-gnu-O'
        domain.compile_cxxflags += ' -I/usr/include/eigen3 -I%s/include ' % hdf5
        domain.compile_cxxflags += ' -I%s/include -I%s/%s/include ' % (petsc_dir,petsc_dir,petsc_arch)
        domain.compile_libs += ' -L%s/%s/lib -lpetsc ' % (petsc_dir,petsc_arch)
        domain.compile_libs += ' /usr/lib64/libX11.so'          \
            + ' /usr/lib64/libpthread.so'                       \
            + ' /usr/lib64/liblapack.so'                        \
            + ' /usr/lib64/libblas.so'                          \
            + ' -L/share/storage/pub/mstorti/hdf5-1814/lib '    \
            + ' -lhdf5_fortran -lhdf5 -lhdf5_cpp '              \
            + ' /usr/lib64/libz.so'                             \
            + ' /usr/lib64/mpich/lib/libmpifort.so'             \
            + ' /usr/lib64/libm.so'                             \
            + ' /usr/lib64/mpich/lib/libmpi.so'                 \
            + ' /usr/lib64/libdl.so '
        domain.compile_fcflags = ' -fPIC '
        # domain.compile_cxxflags += ' -I%s ' %  (pub+"/tinyspline/include")
        # domain.compile_libs += ' -L%s -ltinysplinecxx -ltinyspline ' % (pub+"/tinyspline/lib64)
    elif hostname == "wilbur":
        petsc_dir = '/home/mstorti/PETSC/petsc-3.2-p7'
        petsc_arch = 'linux-gnu-O'
        domain.compile_cxxflags += " -I/state/partition1/apps/hdf5/1.8.18/include/ -I /usr/include/eigen3 "
        domain.compile_libs += ' -L/state/partition1/apps/hdf5/1.8.18/lib'
        domain.compile_cxxflags += ' -I%s/include -I%s/%s/include ' % (petsc_dir,petsc_dir,petsc_arch)
        domain.compile_libs += ' -L%s/%s/lib -lpetsc ' % (petsc_dir,petsc_arch)
        domain.compile_libs += ' -lX11 -lpthread -llapack -lblas -lz -lm -ldl '
        
    domain.compile_libs += ' -lhdf5 -lhdf5_cpp '
    print("domain.compile_cxxflags %s" % domain.compile_cxxflags)
    print("domain.compile_libs %s" % domain.compile_libs)

    if domain.param == None:
        domain.compile_cflags = None
        domain.compile_fcflags = None

    # Debugging options
    #------------------

    # To run the solver through a debugger, domain.debug should contain
    # the matching command-line arguments, such as:
    #   domain.debug = '--debugger=gdb'
    # or (for Valgrind):
    #   domain.debug = 'valgrind --tool=memcheck'
    # or (for Valgrind and ddd):
    #   domain.debug = '--debugger=ddd valgrind --tool=memcheck --vgdb-error=1'

    if domain.param == None:
        domain.debug = None

    # import pprint
    # pprint.pprint(domain.__dict__)

    return

#-------------------------------------------------------------------------------
# End
#-------------------------------------------------------------------------------
