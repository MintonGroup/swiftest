Integrator add-ons have output hooks of their own: an add-on can add columns to ``frames.arrows``, write Arrow streams
next to the core ones, and have them cut back to the frame a run restarts from, which a stream with a ``frame_id``
column gets without extra code. Ringmoons now writes its ring and seed output through them rather than the core
writer, in the same format, so older output reads and restarts as before. ``register_integrator`` takes the
``output_streams`` an integrator writes, and ``SwiftestArrowStore.addon_stream`` reads one. See "Output of an add-on"
in the contributing guide.
