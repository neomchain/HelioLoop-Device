import sys
from helioloop_device.desktop import main

if __name__ == "__main__":
    if "--smoke-test" in sys.argv:
        import tkinter as tk
        from helioloop_device.desktop import Studio
        from helioloop_device.workbench import Workbench
        from helioloop_device.experiment import experiment, templates

        root = tk.Tk()
        root.withdraw()
        app = Studio(root)
        app.run()
        app.future.result(timeout=120)
        app.finish()
        assert app.data is not None and len(next(iter(app.data.values()))) == 41
        bench = Workbench(app, "Optical balance")
        bench.withdraw()
        request = bench.request()
        result = experiment(app.project, request)
        bench.show(app.project, request, result)
        assert len(bench.ax.lines[0].get_xdata()) == 2002
        assert result["summary"]["worst_balance_error"] < 1e-10
        series = experiment(app.project, templates()["Tandem · series"])
        assert 23.7 < series["summary"]["PCE_percent"] < 24.1
        bench.destroy()
        root.update()
        app.close()
    else:
        main()
