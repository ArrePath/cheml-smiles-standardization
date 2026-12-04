# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import cheml_smiles_standardization
import sphinx_rtd_theme

project = "cheml-smiles-standardization"
copyright = "2022-2026, ArrePath, Inc. and contributors"
author = "ArrePath, Inc. and contributors"
release = cheml_smiles_standardization.__version__

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.inheritance_diagram",
    "sphinx.ext.intersphinx",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",  # Add source code links
    "nbsphinx",  # for Jupyter notebooks
    "nbsphinx_link",  # link to notebooks in the docs
]

autosummary_generate = True
autoclass_content = "class"
autodoc_default_flags = ["members", "no-special-members"]

autodoc_typehints = "description"  # show typehints in param list, not signature
autodoc_typehints_description_target = "documented"  # only show for documented params

templates_path = ["_templates"]
exclude_patterns = []


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# html_theme = "alabaster"
# html_static_path = ["_static"]
html_theme = "sphinx_rtd_theme"
html_theme_path = [sphinx_rtd_theme.get_html_theme_path()]
