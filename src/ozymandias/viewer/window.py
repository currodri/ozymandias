"""The window: mouse, keys and a panel around a scene."""

import threading
import time
from dataclasses import replace

import numpy as np

from .look import MODES, Path3D
from .scene import _limits

HELP = """drag: turn        right drag, or shift: move
wheel: zoom       double click: centre here
R: reset view     C: centre on the largest weight
1 2 3 4: light, max, column, mean
K: add view       space: play the path
S: save picture   H: hide this panel   P: parallel"""
MAPS = (
    "magma inferno viridis plasma cividis gray bone hot afmhot "
    "YlGnBu_r YlOrRd_r RdBu_r coolwarm twilight turbo"
).split()
STILL = 64  # passes averaged once nothing moves
PANEL = 345


class Window:
    def __init__(self, scene, canvas=None):
        from wgpu.utils.imgui import ImguiRenderer

        self.scene, self.loop = scene, None
        if canvas is None:
            from rendercanvas.glfw import RenderCanvas, loop

            title = f"Ozymandias - {getattr(scene.ds.reader, 'path', '')}"
            canvas = RenderCanvas(
                size=(1280, 800), title=title, update_mode="ondemand", max_fps=60, vsync=True
            )
            self.loop = loop
        self.canvas = canvas
        self.context = canvas.get_wgpu_context()
        device = scene.drawing.device
        best = self.context.get_preferred_format(device.adapter).removesuffix(
            "-srgb"
        )  # colours are ready to show
        self.context.configure(device=device, format=best)
        self.gui = ImguiRenderer(device, canvas)
        self.gui.set_gui(self._panel)
        self.look = scene.look  # what is asked for; the scene follows when its data are ready
        self.home = scene.view
        self.job = self.result = None
        self.error = ""
        self.message = ""
        self.levels = self._steps()
        self.frames, self.scale, self.moved_at = 0, 1.0, -10.0
        self.last, self.cost = 0.0, 0.02
        self.drag = None
        self.playing = None
        self.shown = True
        self.text = {"field": self.look.field, "weight": self.look.weight or ""}
        self.held = None  # point of the opacity curve being moved
        self.counts = None
        canvas.add_event_handler(
            self._mouse, "pointer_down", "pointer_up", "pointer_move", "wheel", "double_click"
        )
        canvas.add_event_handler(self._key, "key_down")
        canvas.add_event_handler(lambda e: self._changed(), "resize")
        canvas.request_draw(self.draw)

    def run(self):
        self.loop.run()
        if self.job:
            self.job.join()

    # -- data, read in another thread ----------------------------------------------------------

    def _steps(self):
        """Levels at which to show the output while it is read."""
        s = self.scene
        if s.table is not None:
            return []
        if s.given is not None:
            return [None]
        low, high = min(s.ds.meta.levelmin, s.levelmax), s.levelmax
        return sorted({low, (low + high) // 2, high})

    def _work(self):
        """Start reading if something is missing."""
        if self.job is not None:
            return
        s = self.scene
        more = bool(self.levels)
        if not more and not (s.table is not None and self.look is not s.look and s.needs_data(self.look)):
            return
        level, look = self.levels[0] if more else None, self.look

        def job():
            try:
                table = s.read(level) if more else s.table
                self.result = table, look, s.prepare(table, look)
            except Exception as error:
                self.result = error, look, None

        self.job = threading.Thread(target=job, daemon=True)
        self.job.start()

    def _collect(self):
        if self.job is None or self.job.is_alive():
            return
        self.job = None
        first, look, prepared = self.result
        self.result = None
        if isinstance(first, Exception):
            self.error = str(first)
            if self.scene.table is None:
                self.levels = []
            else:
                self.look = self.scene.look
            return
        if self.levels:
            self.levels.pop(0)
        self.scene.use(first, look, prepared)
        self.counts = None
        self._changed(moving=False)
        if self.look is not look:
            self.set(self.look)

    def set(self, look):
        """Ask for another look."""
        self.look = look
        s = self.scene
        if s.table is not None and not s.needs_data(look):
            try:
                s.look = look
                self.error = ""
            except (ValueError, KeyError) as error:
                self.error, self.look = str(error), s.look
        self.counts = None
        self._changed()

    def _try(self, **changes):
        try:
            self.set(self.look.change(**changes))
        except ValueError as error:
            self.error = str(error)

    # -- drawing ----------------------------------------------------------------------------------

    def _changed(self, moving=True):
        self.frames = 0
        if moving:
            self.moved_at = time.perf_counter()
        self.canvas.request_draw()

    def draw(self):
        now = time.perf_counter()
        self._collect()
        self._work()
        if self.playing is not None:
            at = now - self.playing
            self.scene.view = self.scene.flight.at(at)
            self._changed()
            if at > self.scene.flight.length:
                self.playing = None
        texture = self.context.get_current_texture()
        s = self.scene
        moving = now - self.moved_at < 0.15
        if s.table is not None and (moving or self.frames < STILL):
            self._pass(texture.size[:2], moving, now)
        elif s.table is None:
            s.drawing.resize(*texture.size[:2])
        s.drawing.copy_to(texture)
        self.gui.render()
        if moving or self.job or self.playing is not None or (s.table is not None and self.frames < STILL):
            self.canvas.request_draw()

    def _pass(self, size, moving, now):
        """One pass; coarser while something moves, if the GPU cannot keep up."""
        s = self.scene
        if not moving and self.scale < 1:
            self.scale, self.frames = 1.0, 0
        size = tuple(max(int(n * self.scale), 16) for n in size)
        shift = (0.0, 0.0)
        if self.frames:  # even cover of the pixel (R2 sequence)
            shift = tuple((0.5 + self.frames * a) % 1 - 0.5 for a in (0.7548776662466927, 0.5698402909980532))
        begin = time.perf_counter()
        try:
            s.draw(s.view, size, self.frames, shift)
        except ValueError as error:
            self.error = str(error)
            self.frames = STILL
            return
        self.frames += 1
        s.drawing.device.queue.on_submitted_work_done_sync()
        self.cost = 0.7 * self.cost + 0.3 * (time.perf_counter() - begin)
        if moving:
            if self.cost > 0.025 and self.scale > 0.2:
                self.scale = max(self.scale * 0.8, 0.2)
                self.cost *= 0.64
            elif self.cost < 0.009 and self.scale < 1:
                self.scale = min(self.scale * 1.2, 1.0)
            self.frames = 0 if self.scale < 1 else self.frames

    # -- mouse and keys ------------------------------------------------------------------------------

    def _mouse(self, event):
        kind = event["event_type"]
        s = self.scene
        width, height = self.canvas.get_logical_size()
        if kind == "pointer_down":
            move = event["button"] != 1 or "Shift" in event.get("modifiers", ())
            self.drag = event["x"], event["y"], move
            self.playing = None
        elif kind == "pointer_up":
            self.drag = None
        elif kind == "pointer_move":
            if self.drag:
                x, y, move = self.drag
                dx, dy = event["x"] - x, event["y"] - y
                self.drag = event["x"], event["y"], move
                if move:
                    s.view = s.view.moved(-dx / width, dy / width)
                else:
                    s.view = s.view.turned(-4 * dx / width, 4 * dy / width, self.home.up)
                self._changed()
            self.canvas.request_draw()
        elif kind == "wheel":
            self._zoom(np.exp(-0.0015 * event["dy"]))
        elif kind == "double_click":
            self._center_at(event["x"] / width * 2 - 1, (1 - event["y"] / height * 2) * height / width)

    def _zoom(self, factor):
        s = self.scene
        distance = float(np.clip(s.view.distance / factor, 1e-7 * s.width, 20 * s.width))
        s.view = replace(s.view, distance=distance)
        self._changed()

    def _center_at(self, x, y):
        """Move the centre to the cell with the largest weight behind a place in the image."""
        from ..rays.cameras import Lines

        s = self.scene
        if s.table is None:
            return
        view, basis = s.view, s.view.basis
        half = np.tan(np.radians(view.fov) / 2)
        aside = (x * basis[0] + y * basis[1]) * half
        if view.parallel:
            middle = np.asarray(view.target) + aside * view.distance
            d = -basis[2]
            start, end = middle - 2 * s.width * d, middle + 2 * s.width * d
        else:
            d = aside - basis[2]
            d /= np.linalg.norm(d)
            start = view.position
            end = start + d * (view.distance + 3 * s.width)
        rows, distance, length = s.table.crossings(Lines(start, end))[0]
        if len(rows):
            weight = s._pair[1].values[rows]
            k = int(np.argmax(weight))
            at = start + (end - start) / np.linalg.norm(end - start) * float(
                distance[k].d + 0.5 * length[k].d
            )
            s.view = replace(view, target=tuple(at.tolist()))
            self._changed()

    def _center_largest(self):
        s = self.scene
        if s.table is not None:
            row = int(np.argmax(s._pair[1].values))
            s.view = replace(s.view, target=tuple(s.table.raw("position")[row].tolist()))
            self._changed()

    def _key(self, event):
        key = event["key"].lower()
        s = self.scene
        if key == "r":
            s.view = self.home
        elif key == "c":
            self._center_largest()
        elif key in "1234" and len(key) == 1:
            self._try(mode=MODES[int(key) - 1])
        elif key == "k":
            s.flight.add(s.view)
        elif key == " ":
            self._play()
        elif key == "s":
            self._save_picture()
        elif key == "h":
            self.shown = not self.shown
        elif key == "p":
            s.view = replace(s.view, parallel=not s.view.parallel)
        else:
            return
        self._changed()

    def _play(self):
        self.playing = (
            None if self.playing is not None or len(self.scene.flight.views) < 2 else time.perf_counter()
        )

    def _save_picture(self):
        s = self.scene
        if s.table is None:
            return
        name = time.strftime("ozy_%Y%m%d_%H%M%S")
        size = self.canvas.get_physical_size()
        try:
            s.save(name + ".png", size=size, samples=4)
            s.save(name + ".json")
            self.message = f"wrote {name}.png and .json"
        except (OSError, ValueError) as error:
            self.error = str(error)

    # -- the panel --------------------------------------------------------------------------------------

    def _panel(self):
        from imgui_bundle import imgui

        s, look = self.scene, self.look
        if not self.shown:
            return
        imgui.set_next_window_pos((8, 8), imgui.Cond_.first_use_ever)
        imgui.set_next_window_size((PANEL, 0), imgui.Cond_.first_use_ever)
        opened, _ = imgui.begin("Ozymandias", None)
        if opened:
            self._status(imgui)
            imgui.push_item_width(-95)
            self._fields(imgui, look)
            if imgui.collapsing_header("Opacity", imgui.TreeNodeFlags_.default_open):
                self._opacity(imgui, self.look)
            if imgui.collapsing_header("Slice and surface"):
                self._cuts(imgui, self.look)
            if s.points and imgui.collapsing_header("Points", imgui.TreeNodeFlags_.default_open):
                for name, p in s.points.items():
                    changed, on = imgui.checkbox(f"{name} ({len(p['x']):,})", p["shown"])
                    if changed:
                        s.show_points(name, on)
                        self._changed()
            if imgui.collapsing_header("Camera"):
                self._camera(imgui)
            if imgui.collapsing_header("Keys"):
                imgui.text_unformatted(HELP)
            imgui.pop_item_width()
        imgui.end()

    def _status(self, imgui):
        s = self.scene
        if s.table is None:
            imgui.text("reading..." if self.job else "nothing to show")
        else:
            state = "  reading more..." if self.levels else "  working..." if self.job else ""
            imgui.text(f"{len(s.table):,} cells, level {int(s.table.level.max())}{state}")
        if self.error:
            imgui.push_text_wrap_pos(0)
            imgui.text_colored((1, 0.45, 0.4, 1), self.error)
            imgui.pop_text_wrap_pos()
        if self.message:
            imgui.text_disabled(self.message)

    def _names(self):
        ds = self.scene.ds
        return [*ds.fields, *ds.reader.cell_fields]

    def _choose(self, imgui, label, key):
        """A field from a list, or an expression typed in."""
        enter = imgui.InputTextFlags_.enter_returns_true
        done, self.text[key] = imgui.input_text(label, self.text[key], enter)
        imgui.same_line()
        if imgui.begin_combo(f"##{key}", "", imgui.ComboFlags_.no_preview):
            for name in self._names():
                if imgui.selectable(name, name == self.text[key])[0]:
                    self.text[key], done = name, True
            imgui.end_combo()
        return done

    def _fields(self, imgui, look):
        for i, mode in enumerate(MODES):
            if i:
                imgui.same_line()
            if imgui.radio_button(mode, look.mode == mode) and look.mode != mode:
                self._try(mode=mode)
        if self._choose(imgui, "colour", "field"):
            self._try(field=self.text["field"].strip(), limits=None, units=None)
        look = self.look
        at = MAPS.index(look.colormap) if look.colormap in MAPS else -1
        changed, at = imgui.combo("palette", at, MAPS)
        if changed:
            self._try(colormap=MAPS[at])
        self._range(imgui, "limits", "limits", "log", 0)
        if self._choose(imgui, "opacity by", "weight"):
            self._try(weight=self.text["weight"].strip() or None, weight_limits=None, weight_units=None)

    def _range(self, imgui, label, name, log_name, which):
        """Two numbers, and whether the scale is logarithmic."""
        s = self.scene
        if s.table is None or self.job:
            return
        limits = list(s.limits[which])
        enter = imgui.InputTextFlags_.enter_returns_true
        changed, limits = imgui.input_float2(f"{label}##{name}", limits, "%.3g", enter)
        if changed:
            self._try(**{name: tuple(limits)})
        changed, log = imgui.checkbox(f"log##{name}", getattr(self.look, log_name))
        if changed:
            self._try(**{log_name: log, name: None})
        imgui.same_line()
        if imgui.button(f"automatic##{name}"):
            values = s._pair[which].values
            self._try(**{name: _limits(values, getattr(self.look, log_name))})
        imgui.same_line()
        imgui.text_disabled(s.units[which])

    def _opacity(self, imgui, look):
        self._range(imgui, "limits", "weight_limits", "weight_log", 1)
        self._curve(imgui, self.look)
        flags = imgui.SliderFlags_.logarithmic
        changed, value = imgui.slider_float("strength", self.look.strength, 0.01, 1e5, "%.3g", flags)
        if changed:
            self._try(strength=value)

    def _histogram(self):
        if self.counts is None and self.scene.table is not None:
            low, high = self.scene.limits[1]
            values = self.scene._pair[1].values
            values = values[:: max(1, len(values) // 200000)]
            if self.scene.look.weight_log:
                values, low, high = np.log(values[values > 0]), np.log(low), np.log(high)
            counts = np.log1p(np.histogram(values, 100, (low, high))[0])
            self.counts = counts / max(counts.max(), 1e-9)
        return self.counts

    def _curve(self, imgui, look):
        """Opacity against weight, over the histogram of the cells."""
        width, height = imgui.get_content_region_avail().x, 90.0
        corner = imgui.get_cursor_screen_pos()
        imgui.invisible_button("curve", (width, height), imgui.ButtonFlags_.mouse_button_left
                               | imgui.ButtonFlags_.mouse_button_right)  # fmt: skip
        over = imgui.is_item_hovered()
        paint = imgui.get_window_draw_list()
        colour = lambda *c: imgui.color_convert_float4_to_u32(c)  # noqa: E731
        place = lambda x, y: (corner.x + x * width, corner.y + (1 - y) * height)  # noqa: E731
        paint.add_rect_filled(place(0, 1), place(1, 0), colour(0.08, 0.08, 0.08, 1))
        counts = self._histogram()
        if counts is not None:
            for i, n in enumerate(counts):
                paint.add_rect_filled(place(i / 100, n), place((i + 1) / 100, 0), colour(0.3, 0.3, 0.33, 1))
        points = [tuple(p) for p in look.curve]
        for a, b in zip(points, points[1:], strict=False):
            paint.add_line(place(*a), place(*b), colour(1, 0.75, 0.3, 1), 2)
        for p in points:
            paint.add_circle_filled(place(*p), 4, colour(1, 0.85, 0.5, 1))
        if over:
            imgui.set_tooltip("drag points; click to add one; right click to remove")
        mouse = imgui.get_mouse_pos()
        x = float(np.clip((mouse.x - corner.x) / width, 0, 1))
        y = float(np.clip(1 - (mouse.y - corner.y) / height, 0, 1))
        near = min(
            range(len(points)), key=lambda i: abs(points[i][0] - x) * width + abs(points[i][1] - y) * height
        )
        close = abs(points[near][0] - x) * width < 8 and abs(points[near][1] - y) * height < 8
        if over and imgui.is_mouse_clicked(imgui.MouseButton_.left):
            if not close:
                points = sorted([*points, (x, y)])
                near = points.index((x, y))
                self._try(curve=tuple(points))
            self.held = near
        elif over and close and imgui.is_mouse_clicked(imgui.MouseButton_.right) and len(points) > 2:
            del points[near]
            self._try(curve=tuple(points))
        elif self.held is not None and imgui.is_mouse_down(imgui.MouseButton_.left):
            k = min(self.held, len(points) - 1)
            low = points[k - 1][0] if k else 0.0
            high = points[k + 1][0] if k + 1 < len(points) else 1.0
            moved = (min(max(x, low), high), y)
            if moved != points[k]:
                points[k] = moved
                self._try(curve=tuple(points))
        else:
            self.held = None

    def _cuts(self, imgui, look):
        s = self.scene
        changed, on = imgui.checkbox("slice", look.slice is not None)
        if changed:
            new = {"normal": tuple(s.view.basis[2].tolist()), "position": 0.0, "opacity": 1.0, "cut": True}
            self._try(slice=new if on else None)
        if self.look.slice is not None:
            given = {"normal": (0, 0, 1), "position": 0.0, "opacity": 1.0, "cut": True} | self.look.slice
            half = 0.87 * s.width
            position = float(s.ds.length(given["position"]))
            changed, position = imgui.slider_float("position", position, -half, half, "%.4g")
            other, opacity = imgui.slider_float("opacity##slice", given["opacity"], 0, 1)
            third, cut = imgui.checkbox("remove what is in front", given["cut"])
            normal = given["normal"]
            for axis, name in enumerate("xyz"):
                if imgui.button(name):
                    normal, changed = tuple(float(a == axis) for a in range(3)), True
                imgui.same_line()
            if imgui.button("towards me"):
                normal, changed = tuple(s.view.basis[2].tolist()), True
            if changed or other or third:
                self._try(slice=dict(normal=normal, position=position, opacity=opacity, cut=cut))
        if s.table is None:
            return
        changed, on = imgui.checkbox("surface", self.look.surface is not None)
        low, high = s.limits[1]
        if changed:
            middle = float(np.sqrt(low * high)) if self.look.weight_log else 0.5 * (low + high)
            self._try(surface={"value": middle, "opacity": 1.0} if on else None)
        if self.look.surface is not None:
            flags = imgui.SliderFlags_.logarithmic if self.look.weight_log else 0
            now = self.look.surface
            changed, value = imgui.slider_float("value", now["value"], low, high, "%.3g", flags)
            other, opacity = imgui.slider_float("opacity##surface", now.get("opacity", 1.0), 0, 1)
            if changed or other:
                self._try(surface=dict(value=value, opacity=opacity))

    def _camera(self, imgui):
        s = self.scene
        width = s.ds.quantity(s.view.width, "code_length")
        unit = next((u for u in ("Mpc", "kpc", "pc") if width.to_value(u) >= 1), "AU")
        unit = "pc" if unit == "AU" and width.to_value("pc") > 0.01 else unit
        imgui.text(f"image width {float(width.to_value(unit)):.3g} {unit}")
        changed, fov = imgui.slider_float("angle", s.view.fov, 5, 120, "%.0f deg")
        if changed:
            s.view = replace(s.view, fov=fov, distance=s.view.width / (2 * np.tan(np.radians(fov) / 2)))
            self._changed()
        changed, parallel = imgui.checkbox("parallel", s.view.parallel)
        if changed:
            s.view = replace(s.view, parallel=parallel)
            self._changed()
        imgui.same_line()
        changed, box = imgui.checkbox("box", self.look.box)
        if changed:
            s._markers_changed = True
            self._try(box=box)
        flight = s.flight
        imgui.separator_text(f"path: {len(flight.views)} views, {flight.length:.0f} s")
        if imgui.button("add view"):
            flight.add(s.view)
        imgui.same_line()
        if imgui.button("full turn"):
            s.flight = Path3D.around(s.view, self.home.up)
        imgui.same_line()
        if imgui.button("stop" if self.playing is not None else "play"):
            self._play()
            self._changed()
        imgui.same_line()
        if imgui.button("clear"):
            s.flight = Path3D()
        for i, (view, seconds) in enumerate(zip(flight.views, flight.seconds, strict=True)):
            if imgui.small_button(f"go to {i + 1}"):
                s.view = view
                self._changed()
            if i:
                imgui.same_line()
                imgui.set_next_item_width(80)
                changed, seconds = imgui.drag_float(f"s##{i}", seconds, 0.1, 0.1, 1000, "%.1f")
                if changed:
                    flight.seconds[i] = seconds
        if imgui.button("save picture and settings"):
            self._save_picture()
        imgui.text_disabled("ozy view OUTPUT --open FILE.json --movie x.mp4\nmakes the movie of a saved path")
