"""Sphinx configuration: the theme of the Pyharp documentation, with pages in Markdown."""
project = "pyharp-rce"
author = "Jiachen Liu"
copyright = "2026, Jiachen Liu"

extensions = ["myst_parser", "sphinx_copybutton", "sphinx.ext.githubpages"]
myst_heading_anchors = 3

html_theme = "sphinx_rtd_theme"
html_title = "pyharp-rce documentation"
html_baseurl = "https://jiachenliu-atmos.github.io/pyharp_rce/"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_show_sourcelink = False
html_context = {"display_github": True, "github_user": "JiachenLiu-Atmos",
                "github_repo": "pyharp_rce", "github_version": "main", "conf_py_path": "/docs/"}
