Installation
============

.. contents::
   :local:

Prerequisites
-------------
Make sure you have the following prerequisites installed on your system:

- python (>=3.13)
- numpy, scipy, pandas, matplotlib
- ase (>=3.22)
- networkx
- PyYAML, rich

Optional: ``pip install ".[ai]"`` for the natural-language code helpers (needs an OpenAI key).


Installing the Software
-----------------------
Follow these steps to install the software:

1. Clone the repository:

   .. code-block:: bash

      git clone https://github.com/kkjsawantucla/gg.git

2. Navigate to the project directory:

   .. code-block:: bash

      cd gg/


3. Install:

   .. code-block:: bash

      pip install .


Check the installation
----------------------

.. code-block:: bash

   gg --help
   gg --version

Then follow :doc:`tutorial`. Everything runs offline; optional extras are ``.[test]`` (pytest),
``.[docs]`` (Sphinx) and ``.[ai]`` (natural-language helpers, network and API key required).


Updating the Software
---------------------
The code is currently under active development.
To update the software to the latest version, use the following commands:

.. code-block:: bash

   git pull origin main
   pip install . --upgrade
