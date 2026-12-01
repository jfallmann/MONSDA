.. _slurm:

============
Run on Slurm
============

Snakemake
=========

You can either use the slurm profile adapted from
Snakemake-Profiles_ that comes with this repository, or go
through the process of manually creating one, either using the cookiecutter example in the
**Snakemake-Profiles** repository or on your own. You can also adapt the example that comes with this repository and execute

.. _Snakemake-Profiles: https://github.com/Snakemake-Profiles/slurm

.. code-block::

    monsda -j ${cpus} --configfile ${config.json} --directory ${PWD} --profile ${path_to_slurm_profile}


With Snakemake 8 and newer you can alternatively use the executor plugin, e.g. ``--executor slurm`` together with
``--default-resources slurm_account=${account} slurm_partition=${partition}``.

.. note::

    Most generated rules request ``MAXTHREADS`` threads and ``-j`` is capped at ``MAXTHREADS``. Run locally,
    the scheduler therefore only has room for one job at a time, whatever the value of ``MAXTHREADS``, and
    lowering it just makes each job smaller. To run many jobs concurrently, let every rule become its own
    cluster job by using a Slurm profile or executor as shown above.

Further adaptions like grouping of jobs and advanced configs for rule
based performance increase will be tackled in future releases of **MONSDA**.

Nextflow
========

Cluster config for Nextflow follows the description Nextflow-Executors_ and Nextflow-Profiles_. To use **SLURM** as executor you can adapt the profile that comes with this repository and simply append 

.. code-block::
    
    export NXF_EXECUTOR=slurm
    
to the call to **MONSDA**.

.. _Nextflow-Executors: https://www.Nextflow.io/docs/latest/executor.html
.. _Nextflow-Profiles: https://www.Nextflow.io/docs/latest/config.html#config-profiles 