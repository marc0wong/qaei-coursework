# Lottermoser–Unterstrasser supplementary implementation

`lottermoser2025.py` is an unchanged copy of `contrail_properties.py` from the
supplement of Lottermoser & Unterstrasser (2025), *High-resolution modeling of
early contrail evolution from hydrogen-powered aircraft*.

Source: https://doi.org/10.5194/acp-25-7903-2025-supplement

Copyright Annemarie Lottermoser and Simon Unterstrasser. The supplement title
page states CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/), with a
notice that individual components can differ. No separate license is supplied
in the Python file; its authorship and request to contact the authors are
preserved verbatim. No author has been contacted by this code or agent.

The wrapper lives outside this source. The published source includes an example
call on import, and a scalar-oriented bisection implementation. We call it one
state at a time. Both activated-ice and emitted-soot denominators are reported.
Application to G650ER conditions is an extrapolation, not a validation of the
parameterization for this aircraft.
