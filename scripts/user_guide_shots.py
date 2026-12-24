"""Take the User guide's pictures (USER-GUIDE-1) in the real main window: src/quantabench/user_guide/img/*.png.

    xvfb-run -a -s "-screen 0 1700x1200x24" python scripts/user_guide_shots.py [NAME ...]      # Linux, headless
    python scripts/user_guide_shots.py [NAME ...]                                              # Windows, macOS

Opens the window with throwaway settings (never the user's own), builds a few small molecules, writes example files for
what a guide should not compute anew (an MD run's outputs, two computers) and saves one picture per name, all of them by
default. ``--measured CACHE.sqlite`` is a ``quantabench-cli measured perfluorohexane --cache`` file for the Measured
properties picture, which is skipped without one. Run it again when a dock changes, and look at every picture: nothing
here checks them. As in ``model_kit_smoke.py`` each picture is the window's grab with the 3D view's own screenshot painted
into its place. The pictures are cut to 256 colours, which keeps each under about 200 kB.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
IMG = ROOT / "src" / "quantabench" / "user_guide" / "img"
SIZE = (1280, 800)
MOLECULES = (("OCCC(F)(F)C(F)(F)F", "2-2-FTOH"), ("OC(=O)C(F)(F)C(F)(F)C(F)(F)F", "PFBA"), ("CCCCCCO", "hexanol"),
             ("c1ccccc1O", "phenol"), ("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "C6F14"), ("CCCCCC", "hexane"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("names", nargs="*")
    ap.add_argument("--measured", metavar="CACHE.sqlite")
    ap.add_argument("--out", type=Path, default=IMG)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp()) / "QuantaBench"        # the pictures show this path
    tmp.mkdir()
    for var, sub in (("QUANTABENCH_SETTINGS_DIR", "settings"), ("QUANTABENCH_WINDOW_STATE", "window.ini"),
                     ("QUANTABENCH_CACHE_DIR", "cache"), ("QUANTABENCH_WORKER_STATE", "worker"),
                     ("QUANTABENCH_SCRATCH_DIR", "scratch")):
        os.environ[var] = str(tmp / sub)

    shots = Shots(args.out, tmp, args.measured)
    names = args.names or [n[3:] for n in dir(shots) if n.startswith("do_")]
    for name in names:
        getattr(shots, f"do_{name.replace('-', '_')}")()
    shots.close()
    return 0


class Shots:
    def __init__(self, out: Path, tmp: Path, measured: str | None):
        from PySide6.QtGui import QColor, QPalette
        from PySide6.QtWidgets import QApplication

        self.out, self.tmp, self.measured = out, tmp, measured
        self.app = QApplication.instance() or QApplication([])
        self.app.setStyle("Fusion")
        pal = QPalette()                                  # light, whatever this computer uses
        for role, color in ((QPalette.ColorRole.Window, "#f3f3f1"), (QPalette.ColorRole.Base, "#ffffff"),
                            (QPalette.ColorRole.AlternateBase, "#f7f7f5"), (QPalette.ColorRole.Text, "#1b1b1a"),
                            (QPalette.ColorRole.WindowText, "#1b1b1a"), (QPalette.ColorRole.Button, "#ececea"),
                            (QPalette.ColorRole.ButtonText, "#1b1b1a"), (QPalette.ColorRole.Highlight, "#2a78d6"),
                            (QPalette.ColorRole.HighlightedText, "#ffffff")):
            pal.setColor(role, QColor(color))
        self.app.setPalette(pal)
        self._runs()
        self._machines()
        from quantabench import settings as sm
        from quantabench.gui.main_window import MainWindow

        s = sm.Settings(output_dir=str(tmp / "runs"))
        s.build.refine_method = "mmff"
        self.win = MainWindow(s)
        self.win.resize(*SIZE)
        self.win.show()
        self.settle(0.5)
        self._build()

    # ------------------------------------------------------------------ helpers
    def settle(self, seconds: float = 0.4) -> None:
        self.wait(lambda: False, seconds)

    def wait(self, cond, seconds: float) -> bool:
        from PySide6.QtCore import QEvent

        end = time.time() + seconds
        while not cond() and time.time() < end:
            self.app.processEvents()
            self.app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
            time.sleep(0.02)
        return cond()

    def save(self, pixmap, name: str) -> None:
        from PIL import Image
        from PySide6.QtCore import QBuffer, QIODevice

        buf = QBuffer()
        buf.open(QIODevice.OpenModeFlag.ReadWrite)
        pixmap.save(buf, "PNG")
        img = Image.open(io.BytesIO(bytes(buf.data()))).convert("RGB")
        path = self.out / f"{name}.png"
        # part of the palette for colours and for true greys: median cut alone gives nearly all of it to the window's
        # light greys, and the 3D view's shades and the black text take a tint
        small = img.resize((img.width // 2, img.height // 2))
        pixels = img.get_flattened_data() if hasattr(img, "get_flattened_data") else img.getdata()
        vivid = [px for px in pixels if max(px) - min(px) > 24][::3]
        if vivid:
            strip = Image.new("RGB", (len(vivid), 1))
            strip.putdata(vivid)
            both = Image.new("P", (1, 1))
            a = strip.quantize(128, dither=Image.Dither.NONE).getpalette()[:384]
            greys = [v for g in range(0, 256, 5) for v in (g, g, g)]          # 52 of them
            b = small.quantize(76, dither=Image.Dither.NONE).getpalette()[:228]
            both.putpalette((a + greys + b + [0] * 768)[:768])
            img = img.quantize(palette=both, dither=Image.Dither.NONE)
        else:
            img = img.quantize(256, dither=Image.Dither.NONE)
        img.save(path)
        print(f"{path.name}: {img.width} x {img.height}, {path.stat().st_size // 1024} kB")

    def grab(self):
        """The main window with the 3D view's own screenshot in its place."""
        from PySide6.QtCore import QPoint, QRect
        from PySide6.QtGui import QImage, QPainter

        self.settle()
        pm = self.win.grab()
        v = self.win.viewer
        if v.error or not v.isVisible():
            return pm
        v.render_now()
        arr = v.plotter.screenshot(None, return_img=True)
        h, w = arr.shape[:2]
        img = QImage(arr.tobytes(), w, h, 3 * w, QImage.Format.Format_RGB888)
        widget = v.plotter.interactor
        p = QPainter(pm)
        p.drawImage(QRect(widget.mapTo(self.win, QPoint(0, 0)), widget.size()), img)
        p.end()
        return pm

    def close(self) -> None:
        self.win.close()
        self.wait(lambda: self.win.closed, 30)

    # ------------------------------------------------------------------ what the pictures show
    def _build(self) -> None:
        """The molecules, built (force field: seconds)."""
        from quantabench.chem.inputs import from_smiles

        self.win.add_inputs([from_smiles(smi, id=ident) for smi, ident in MOLECULES])
        self.settle()
        from quantabench import resources
        from quantabench.chem import external, pipeline

        method = "xtb-gfn2" if external.find_program("xtb") else "tblite-gfn2" if resources.has_package("tblite") else "mmff"
        cfg = pipeline.BuildConfig(method=method, max_conformers=20, refine_top=6, rank_method="refine", protonate=False,
                                   xtb_properties=False, frequencies=True, threads=2, output_dir=str(self.tmp / "runs"))
        ids = [ident for _smi, ident in MOLECULES]
        todo, cfg, run_dir = self.win.prepare_run(ids, cfg)
        self.win.submit_job(todo, cfg, run_dir, ids, name=f"Run all: {len(ids)} molecules")
        self.wait(lambda: self.win.worker is not None, 20)
        if not self.wait(lambda: self.win.worker is None, 900):
            raise SystemExit("the example molecules did not finish")
        self.win.mol_list.select_id("2-2-FTOH")
        self.settle(1.0)

    def _runs(self) -> None:
        """An example slab run, half way: σ around 12.4 mN/m with the noise a real one has."""
        import numpy as np

        from quantabench.md import sim

        f = self.tmp / "runs" / "c6f14-slab-r1"
        f.mkdir(parents=True)
        (f / "liquid_setup.json").write_text(json.dumps({"config": {"timestep": 1.0, "settle_ns": 2.0,
                                                                    "reference_sigma": 12.23}}))
        (f / "slab_box.txt").write_text("QB_SLAB lx 40 ly 40 lz 200 zlo -100 dt 1 settle_steps 2000000 T 298.15\n")
        rng = np.random.default_rng(3)
        steps = np.arange(1, 7501) * 1000
        t = steps / 1e6
        s = 12.4 + 6 * np.exp(-t / 0.4) + rng.normal(0, 14.0, len(t))
        (f / "sigma_kb.txt").write_text("".join(f"{a} {b:.3f}\n" for a, b in zip(steps, s)))
        run = sim.Run("liquid-slab", name="c6f14-slab-r1", state="paused", engine="openmm")
        run.protocol = sim.Protocol("liquid-slab", "Liquid slab", [
            sim.Part("bulk", "in.bulk", "log.bulk", stages=[sim.Stage("npt", "npt", 0, 1_000_000, 1.0)]),
            sim.Part("slab", "in.slab", "log.slab", stages=[
                sim.Stage("settle", "nvt", 0, 2_000_000, 1.0), sim.Stage("production", "nvt", 2_000_000, 12_000_000, 1.0)])])
        run.segments = [sim.Segment(1, "bulk", machine="workstation", log="log.bulk", first_step=0, last_step=1_000_000,
                                    status="done"),
                        sim.Segment(2, "slab", machine="workstation", log="log.slab", first_step=0, last_step=7_500_000,
                                    end={"kind": "pause", "step": 7_500_000}, status="paused")]
        run.save(f)

    def _machines(self) -> None:
        """Two example computers, answered here instead of over the network."""
        from quantabench.dist import client, profile

        here = "laptop"
        profile.machine_name = lambda: here
        profs = [profile.MachineProfile(name="workstation", os="Windows 11", cpu="AMD Ryzen 9 (12 cores)", physical_cores=12,
                                        logical_cores=24, ram_gb=32, gpus=[{"name": "Radeon RX 9060 XT"}],
                                        throughput={"mmff@cpu": 9000.0, "aimnet2@cuda:0": 4000.0},
                                        address="http://workstation:8765"),
                 profile.MachineProfile(name=here, os="macOS", cpu="Apple M3", physical_cores=8, logical_cores=8,
                                        ram_gb=16, throughput={"mmff@cpu": 4200.0})]
        profile.load_profiles = lambda *_a, **_k: list(profs)
        ref = client.WorkerRef(name="workstation", url="http://workstation:8765", source="registry",
                               info={"queue": {"running": [], "queued": []}, "profile": profs[0].to_dict()})
        client.discover = lambda *_a, **_k: {"workstation": ref}

    # ------------------------------------------------------------------ the pictures, one method each
    def _workspace(self, key: str, molecule: str = "2-2-FTOH") -> None:
        self.win.set_workspace(key)
        self.win.mol_list.select_id(molecule)
        self.settle(0.8)
        self.win.viewer.reset_camera()

    def do_calculate(self) -> None:
        self._workspace("calculate")
        self.win.bottom_tabs.setCurrentIndex(0)
        self.save(self.grab(), "calculate")

    def do_analyze(self) -> None:
        self._workspace("analyze")
        self.save(self.grab(), "analyze")

    def do_spectrum(self) -> None:
        self._workspace("analyze", "phenol")
        dock = next(d for d in (getattr(self.win, n, None) for n in ("spectra_dock", "spectrum_dock")) if d is not None)
        dock.raise_()
        self.save(self.grab(), "spectrum")

    def do_simulate(self) -> None:
        self._workspace("simulate", "C6F14")
        p = self.win.simulate_panel
        p.steps.open("system")
        p.use_selected()
        self.save(self.grab(), "simulate")

    def do_simulate_runs(self) -> None:
        self._workspace("simulate", "C6F14")
        p = self.win.simulate_panel
        p.steps.open("runs")
        p.scan_runs()
        self.wait(lambda: p.run_box.count() > 0, 20)
        dock = self.win.simulate_dock
        dock.setFloating(True)                            # tall enough for the whole step
        dock.resize(520, 930)
        self.settle(1.5)
        self.save(p.grab(), "simulate-runs")
        dock.setFloating(False)
        self.settle(0.5)

    def do_machines(self) -> None:
        self._workspace("calculate")
        d = self.win.machines_dock
        d.show()
        d.raise_()
        self.win.machines_panel.check_workers()
        self.wait(lambda: not self.win.machines_panel._busy, 20)
        self.settle(0.5)
        self.save(self.grab(), "machines")

    def do_monolayer(self) -> None:
        self.win.mol_list.select_id("PFBA")
        self.settle(0.8)
        self.win.show_monolayer_calculator()
        self.settle(0.8)
        self.save(self.win._monolayer_dialog.grab(), "monolayer")
        self.win._monolayer_dialog.close()

    def do_finder(self) -> None:
        from quantabench import finder

        self.win.show_property_finder()
        d = self.win._finder_dialog
        d.use_smiles("OCCC(F)(F)C(F)(F)F")
        d.resize(860, 520)
        d.list.setCurrentRow([p.key for p in finder.PROPERTIES].index("density"))
        self.save(d.grab(), "finder")
        d.close()

    def do_partition(self) -> None:
        from quantabench.chem import partition as P

        if not P.available()[0]:
            print("partition: skipped, no xtb program here")
            return
        self.win.mol_list.select_id("2-2-FTOH")
        self.win.show_partition_coefficients()
        d = self.win._partition_dialog
        d.smiles.setText("OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F")
        d.rel_smiles.setText("OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F")
        d.rel_key.setCurrentIndex(d.rel_key.findData("log_kow"))
        d.rel_value.setValue(3.30)
        d.conformers.setValue(4)
        d.compute()
        self.wait(lambda: d._stop is None, 600)
        self.settle(0.5)
        self.save(d.grab(), "partition")
        d.close()

    def do_measured(self) -> None:
        if not self.measured:
            print("measured: skipped, no --measured CACHE.sqlite")
            return
        from quantabench.chem import measured as M
        from quantabench.chem import thermoml as T
        from quantabench.gui import measured_dialog

        client = T.ThermoMLClient(self.measured, offline=True)
        ans = M.look_up("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", list(T.DEFAULT_KEYS), client=client, archive=True)
        client.close()
        ans.query, ans.cas = "perfluorohexane", "355-42-0"
        d = measured_dialog.show_for(self.win, "perfluorohexane", ask=False)
        d.use_answer(ans)
        self.settle(0.5)
        self.save(d.grab(), "measured")
        d.close()


if __name__ == "__main__":
    raise SystemExit(main())
