Timing benchmark
================

- ``test_timings.py``: wall-clock benchmark of MESA Custom Colors
  configurations against a run with ``use_colors = .false.``. It has the same
  code as ``python_helpers/test_timings.py`` in the MESA
  ``star/test_suite/custom_colors`` test case. In that test case, run ``./mk``
  and then ``python3 python_helpers/test_timings.py``. It writes plots and a CSV
  summary to ``test_results/timing/``.
- ``plot_timing_feature_breakdown.py``: draws ``timing_feature_breakdown.pdf``
  (Matplotlib 3.11.2)::

      python plot_timing_feature_breakdown.py

  The five bar heights are typed into the script.
