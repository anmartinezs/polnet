{{ fullname | escape | underline }}

{# One page per module, written by autosummary at build time. A package's
   own page shows its docstring and the table of its submodules: what a
   package re-exports is documented once, in the module that defines it. #}
.. automodule:: {{ fullname }}
{%- if not all_modules %}
   :members:
   :undoc-members:
   :show-inheritance:
{%- endif %}

{% if all_modules %}
.. rubric:: Modules

.. autosummary::
   :toctree:
   :recursive:
{% for item in all_modules %}
   {{ item }}
{%- endfor %}
{% endif %}
