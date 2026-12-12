from iotbx import mtz
import os
# settings (environment variables; see compute_settings.sourceme.template):
BENCH = os.environ.get("BENCH") or os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))
SOLVENT_EXAMPLE = os.environ.get("SOLVENT_EXAMPLE") or os.path.join(os.getcwd(), "phenix_user_solvent/example")
def fl(fn, lab="FreeR_flag"):
    return {x.info().label_string(): x for x in mtz.object(fn).as_miller_arrays()}[lab]
E = SOLVENT_EXAMPLE + "/"
ref = fl(E + "refme.mtz")
for fn in (E + "1aho.mtz", BENCH + "/test_1aho_long/1aho.mtz"):
    for lab in ("FreeR_flag", "FREE"):
        a = fl(fn, lab); r, b = ref.common_sets(a)
        free = (r.data() == 0)
        print(fn.split("/")[-3], lab, "n", b.size(), "values", sorted(set(b.data()))[:3], "...",
              "refme-free that are", lab, "==0: %d/%d" % ((b.data().select(free) == 0).count(True), free.count(True)),
              " ==1: %d" % ((b.data().select(free) == 1).count(True)))
