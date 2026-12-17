"""Run TfC Tools end to end on a GeoPackage, without opening QGIS.

Starts a headless QGIS, loads the plugin from a folder, runs a set of tools
on a test GeoPackage and reports, per tool, whether it finished, how long it
took and which files it wrote. Exit code 0 only if every tool succeeded.

Run it with the Python that ships with the QGIS you want to test:

  Windows (OSGeo4W / QGIS installer), from the "OSGeo4W Shell":
      python-qgis scripts\\run_tools_e2e.py ^
          --plugin-dir "%APPDATA%\\QGIS\\QGIS3\\profiles\\default\\python\\plugins" ^
          --gpkg D:\\test\\sousse.gpkg
      (QGIS 4: the profile folder is ...\\QGIS\\QGIS4\\profiles\\default\\...)

  Linux / conda:
      python scripts/run_tools_e2e.py --plugin-dir ~/plugins --gpkg sousse.gpkg

--plugin-dir is the folder that CONTAINS the tfc_tools folder. The GeoPackage
should be an RL2GPKG / SDI2GPKG export (it is copied first; the original is
never changed). Tools run in this order: Refresh, GIS2GTFS, then the five
analytics tools, all on the same copy, as in the edit -> refresh -> export
workflow. Use --only to pick tools, e.g. --only tfc_tools:speed_delay

The first run may install the plugin's pinned libraries (sqlalchemy,
GeoAlchemy2) into tfc_tools/libs with pip, as the plugin does in QGIS.
"""
import argparse
import os
import shutil
import sys
import tempfile
import time
import traceback


def build_runs(gpkg, out_dir):
    """(algorithm id, parameters) for each tool to exercise on a GeoPackage."""
    def folder(name):
        p = os.path.join(out_dir, name)
        os.makedirs(p, exist_ok=True)
        return p

    analytics = {"SDI_SOURCE": 1, "SDI_GPKG": gpkg, "OUTPUT_FORMATS": [0, 1, 2]}
    return [
        ("tfc_tools:refresh_sdi_derived_layers",
         {"SDI_SOURCE": 1, "SDI_GPKG": gpkg}),
        ("tfc_tools:GIS2GTFS",
         {"SDI_SOURCE": 1, "SDI_GPKG": gpkg, "DATA_RAW_DIR": folder("gtfs_raw"),
          "DATA_DIR": folder("gtfs"), "FEED_VERSION": "e2e-test",
          "START_DATE": "20260101", "END_DATE": "20261231"}),
        ("tfc_tools:speed_delay", dict(analytics, OUTPUT_FOLDER=folder("speed_delay"))),
        ("tfc_tools:interchange_hubs", dict(analytics, OUTPUT_FOLDER=folder("interchange_hubs"))),
        ("tfc_tools:headway_regularity", dict(analytics, OUTPUT_FOLDER=folder("headway_regularity"))),
        ("tfc_tools:revenue_estimator",
         {"SDI_SOURCE": 1, "SDI_GPKG": gpkg, "OUTPUT_FORMATS": [0, 1, 2],
          "OUTPUT_FOLDER": folder("revenue")}),
        ("tfc_tools:Vehicle and Passenger Flow Estimator",
         {"SDI_SOURCE": 1, "SDI_GPKG": gpkg, "OUTPUT_FORMATS": [0, 1, 2],
          "OUTPUT_FOLDER": folder("flow")}),
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plugin-dir", required=True,
                    help="folder that contains the tfc_tools plugin folder")
    ap.add_argument("--gpkg", required=True, help="test GeoPackage (not modified)")
    ap.add_argument("--out", help="output folder (default: a new temp folder)")
    ap.add_argument("--only", nargs="*", help="run only these algorithm ids")
    ap.add_argument("--timezone", default="",
                    help="local time zone for Refresh, if the GeoPackage has none stored")
    args = ap.parse_args()

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    sys.path.insert(0, os.path.abspath(args.plugin_dir))

    from qgis.core import Qgis, QgsApplication, QgsProcessingFeedback
    app = QgsApplication([], False)
    app.initQgis()
    # Processing ships as a core plugin; make sure Python can find it.
    sys.path.append(os.path.join(QgsApplication.pkgDataPath(), "python", "plugins"))
    from processing.core.Processing import Processing
    import processing
    Processing.initialize()

    # Nobody is there to click OK: print message boxes instead of blocking.
    from qgis.PyQt.QtWidgets import QMessageBox

    def _no_dialog(kind):
        def show(_parent, title, text, *a, **k):
            print(f"[{kind} dialog suppressed] {title}: {str(text)[:400]}")
            return QMessageBox.StandardButton.Ok
        return staticmethod(show)
    for _kind in ("critical", "warning", "information", "question"):
        setattr(QMessageBox, _kind, _no_dialog(_kind))

    from tfc_tools.tfc_tools_provider import TfCToolsProvider
    provider = TfCToolsProvider()
    QgsApplication.processingRegistry().addProvider(provider)

    out_dir = args.out or tempfile.mkdtemp(prefix="tfc_tools_e2e_")
    os.makedirs(out_dir, exist_ok=True)
    gpkg = os.path.join(out_dir, "input_copy.gpkg")
    shutil.copyfile(args.gpkg, gpkg)

    print(f"QGIS {Qgis.version()} | plugin from {args.plugin_dir}")
    print(f"input copy: {gpkg}\noutputs:    {out_dir}\n")

    class Feedback(QgsProcessingFeedback):
        def __init__(self):
            super().__init__()
            self.errors = []

        def reportError(self, error, fatalError=False):
            self.errors.append(error)

    results = []
    for alg_id, params in build_runs(gpkg, out_dir):
        if args.only and alg_id not in args.only:
            continue
        alg = QgsApplication.processingRegistry().algorithmById(alg_id)
        if alg is None:
            results.append((alg_id, "MISSING", 0.0, "algorithm not registered"))
            continue
        if alg_id.endswith("refresh_sdi_derived_layers") and args.timezone:
            params = dict(params, local_timezone=args.timezone)
        # Drop parameters this version of the tool does not have.
        names = {p.name() for p in alg.parameterDefinitions()}
        params = {k: v for k, v in params.items() if k in names}

        fb = Feedback()
        t0 = time.time()
        try:
            out = processing.run(alg_id, params, feedback=fb)
            status, note = "OK", ", ".join(f"{k}={v}" for k, v in (out or {}).items())[:160]
        except Exception as exc:
            status, note = "FAIL", f"{type(exc).__name__}: {exc}"[:300]
            traceback.print_exc()
        if fb.errors and status == "OK":
            note += f" | {len(fb.errors)} reported error(s): " + fb.errors[0][:120]
        results.append((alg_id, status, time.time() - t0, note))
        print(f"{status:4} {time.time() - t0:6.1f}s  {alg_id}  {note}")

    QgsApplication.exitQgis()
    failed = [r for r in results if r[1] != "OK"]
    print(f"\n{len(results) - len(failed)}/{len(results)} tools succeeded")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
