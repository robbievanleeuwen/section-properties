.. _label-contributing:

Contributor Guide
=================

Thank you for your interest in improving this project. This project is open-source
under the `MIT license <https://opensource.org/licenses/MIT>`__ and welcomes
contributions in the form of bug reports, feature requests, and pull requests.

Here is a list of important resources for contributors:

-  `Source Code <https://github.com/robbievanleeuwen/section-properties>`__
-  `Documentation <https://sectionproperties.readthedocs.io/>`__
-  `Issue Tracker <https://github.com/robbievanleeuwen/section-properties/issues>`__
-  :doc:`Code of Conduct <codeofconduct>`

Using AI tools
--------------

Questions and contributions are welcome whatever your background. You don't need
an engineering qualification or a proposed fix to ask why a result looks wrong.

You can use AI tools to help with code, analysis, documentation and replies.
These guidelines apply to everyone, including maintainers. You are responsible
for what you submit. Please don't let an agent post on your behalf.

Questions, answers and reviews
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- If you're stuck, tell us what you tried and what surprised you. A small
  example often helps.
- Read the thread before replying. If AI generated your reply, check it before
  posting, disclose that you used AI and be ready to explain the reasoning.
  Avoid repeating an existing answer unless you have something to add.
- Give others a way to check technical claims. A short calculation, a reference
  you've read or a reproducible example can be enough. Include relevant
  assumptions such as units, axis conventions or mesh size. Make clear what
  you've verified and where you're unsure.

Pull requests
^^^^^^^^^^^^^

Review and understand the whole change. Explain why it's needed, which tests
you ran and what you couldn't verify. If a change affects numerical results,
explain how you independently checked the expected values. Check references,
respect licences and credit any material you reuse.

When to disclose AI use
^^^^^^^^^^^^^^^^^^^^^^^

If AI made a substantial contribution to a pull request or technical post,
include a brief note in the PR description, issue, discussion post, comment or
review itself. Say what AI helped with and how you checked it. This includes
generating code, developing a calculation or drafting a technical answer.

For example, "I used AI to draft the mesh refinement script. I checked the
dimensions against the drawing and ran the script locally."

No disclosure is needed for spelling, grammar, translation or polishing your
own wording without changing its meaning.

Follow-up
^^^^^^^^^

If we need more information to assess a contribution, we'll ask once. If the
information isn't provided, we may close the issue or pull request, or leave
the discussion there. We may ignore obvious spam without replying.

How to report a bug
-------------------

Report bugs on the `Issue Tracker <https://github.com/robbievanleeuwen/section-properties/issues>`__.

When filing an issue, make sure to answer these questions:

-  Which operating system and Python version are you using?
-  Which version of this project are you using?
-  What did you do?
-  What did you expect to see?
-  What did you see instead?

The best way to get your bug fixed is to provide a test case, and/or steps to reproduce
the issue.

How to request a feature
------------------------

Features that improve ``sectionproperties`` can be suggested on the
`Issue Tracker <https://github.com/robbievanleeuwen/section-properties/issues>`__.
It's a good idea to first submit the proposal as a feature request prior to submitting a
pull request as this allows for the best coordination of efforts by preventing the
duplication of work, and allows for feedback on your ideas.

How to set up your development environment
------------------------------------------
``sectionproperties`` uses ``uv`` for python project management. ``uv`` can be installed
on using the standalone installer:

.. code:: shell

   curl -LsSf https://astral.sh/uv/install.sh | sh

Installation instructions for other methods and Windows can be found
`here <https://docs.astral.sh/uv/getting-started/installation/>`__.

``uv`` can then be used to install the latest compatible version of python:

.. code:: shell

   uv python install 3.14

``sectionproperties`` and it's development dependencies can be installed with:

.. code:: shell

   uv sync

Specific extras (e.g. ``numba``) can be installed with the ``--extra`` flag or all
extras with the ``--all-extras`` flag:

.. code:: shell

   uv sync --extra numba
   uv sync --all-extras

If you want to build the documentation locally, you will need to install ``pandoc``. The
`installation method <https://pandoc.org/installing.html>`__ depends on what OS you are
running.

To run a script using the development virtual environment, you can run:

.. code:: shell

   uv run example.py

Refer to the ``uv`` `documentation <https://docs.astral.sh/uv/>`__ for more information
relating to using ``uv`` for project management.

How to test the project
-----------------------

Pre-commit
^^^^^^^^^^

`Pre-commit <https://pre-commit.com/>`__ ensures code quality and consistency by running
the ``ruff`` linter and formatter, stripping out execution cells in jupyter notebooks,
and running several pre-commit hooks.

These can be run against all files in the project with:

.. code:: shell

   uv run pre-commit run --all-files

However, the best way to ensure code quality is by installing the git pre-commit hook:

.. code:: shell

   uv run pre-commit install

This will run ``pre-commit`` against all changed files when attempting to
``git commit``. You will need to fix the offending files prior to being able to commit a
change unless you run ``git commit --no-verify``.

Type Checking
^^^^^^^^^^^^^

``sectionproperties`` uses ``pyright`` to ensure strict type-checking where possible.
``pyright`` can be run on all files with:

.. code:: shell

   uv run pyright

Tests
^^^^^

The ``sectionproperties`` tests are located in the ``tests/`` directory and are written
using the `pytest <https://pytest.readthedocs.io/>`__ testing framework. The test suite
can be run with:

.. code:: shell

   uv run pytest -m 'not benchmark_suite'

Benchmarks
""""""""""

If the code you are modifying may affect the performance of ``sectionproperties``, it is
recommended that you run the benchmarking tests to verify the performance before and
after your changes. There are three different benchmarking suites: ``geometry``,
``meshing`` and ``analysis``. These can be run like this:

.. code:: shell

   uv run pytest -m benchmark_geom
   uv run pytest -m benchmark_mesh
   uv run pytest -m benchmark_analysis

Note that a plot of the results can be generated by adding the ``--benchmark-histogram``
option to the above commands.

Documentation
-------------

You can build the documentation locally with:

.. code:: shell

   uv run sphinx-build docs docs/_build

Make sure that you have a recent version of ``pandoc`` installed so that the example
notebooks can be generated.

Note that all pull requests also build the documentation on Read the Docs, so building
the documentation locally is not required.

How to submit changes
---------------------

Open a `pull request <https://github.com/robbievanleeuwen/section-properties/pulls>`__
to submit changes to this project.

Your pull request needs to meet the following guidelines for acceptance:

-  The test suite, pre-commit and pyright checks must pass without errors and warnings.
-  Include unit tests. This project aims for a high code coverage.
-  If your changes add functionality, update the documentation
   accordingly.

It is recommended to open an issue before starting work on anything.
This will allow a chance to talk it over with the owners and validate
your approach.
