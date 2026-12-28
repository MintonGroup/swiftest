The facets of a mesh now exchange light under ``facet_radiation``: they take back the momentum of the photons they
catch from each other, and absorb, scatter and re-emit them through every bounce. This changes results for concave
meshes, where shadows alone lost the energy that lands on the shading facets and could reverse the sign of YORP or
BYORP. ``facet_self_interaction`` selects ``"NONE"``, ``"SHADOW"`` (the earlier behavior), ``"RECAPTURE"`` or
``"HEATING"`` (the default), and ``facet_view_rays`` the rays traced from each facet for the view factors.
``facet_mutual_heating=True`` adds the light that meshes scatter and radiate onto each other.
:meth:`ShapeModel.radiation_recoil <swiftest.shape.ShapeModel.radiation_recoil>` takes ``self_interaction=``. See
:ref:`byorp` and :issue:`289`.
