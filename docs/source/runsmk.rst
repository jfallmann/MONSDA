===================
Start a pipline run
===================


Snakemake
---------

Activate the **MONSDA** conda environment and run


.. code-block::
    
    monsda --help


to see the help and available options that will be passed through to **Snakemake**.

To start a job with **Snakemake**, which is the default, run

.. code-block::

    monsda -j NUMBER_OF_CORES -c YOUR_CONFIG.json --directory ${PWD}


or add additional arguments for **Snakemake** as you see fit,
**Snakemake** currently defaults to mamba as conda frontend. Please be aware that for that to work one should follow the recommendations at MAMBA_. However, using conda-libmamba-solver, the conda frontend can lead to an even better and more stable experience. We currently recommend to set a fixed directory to store environments (here conda_envs) and run the conda frontend.  

.. _MAMBA: https://mamba.readthedocs.io/en/latest/mamba-installation.html

.. code-block::
    
    --conda-frontend conda --conda-prefix path_to_conda_envs


Nextflow
--------

To run **MONSDA** in **Nextflow** mode just add '--nextflow'

.. code-block::

    monsda --nextflow -j NUMBER_OF_CORES -c YOUR_CONFIG.json --directory ${PWD}


As with **Snakemake** additional arguments for **Nextflow** can be added and will be passed through.


.. _run-conda-container:

Conda or a container
--------------------

Without another option **MONSDA** runs the tools in conda environments, it adds
``--software-deployment-method conda`` to the calls of **Snakemake** and ``-with-conda`` to those
of **Nextflow**. Give one of these options for the container images instead:

.. code-block::

    monsda --use-apptainer ...                          # or --use-singularity, --sdm apptainer
    monsda --nextflow -with-apptainer ...               # or -with-singularity, -profile apptainer

**MONSDA** then adds no option for conda, and the scripts it comes with are called at their place
inside the image (``/opt/MONSDA/scripts``, the value of ``BINS`` in the generated configs). It
looks at the options of the command line only, and knows a **Nextflow** profile by its name,
``apptainer`` (the one in ``profile_nextflow``) or ``singularity``: for a container that another
profile or ``nextflow.config`` enables, give the option as well. ``-with-conda`` for **Nextflow** can be given with or
without the path of an environment. ``-without-conda`` without a container runs the tools that are
on the ``PATH``, **MONSDA** warns that this will most likely not work.

``-resume`` is handed on to **Nextflow**. **MONSDA** writes the workflows again in any case, so a
change of the config takes effect in a resumed run.
