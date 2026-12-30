"""Drawing with WebGPU: Metal on Apple computers, Vulkan or DirectX elsewhere."""

from pathlib import Path

import numpy as np
import wgpu

SHADER = Path(__file__).with_name("shader.wgsl")
SETTINGS = np.dtype(
    [(n, "4f4") for n in ("right", "up", "back")]
    + [("eye_cell", "4i4"), ("eye_inside", "4f4"), ("size", "4i4"), ("low", "4i4")]
    + [(n, "4f4") for n in ("colour", "weight", "plane", "slice", "surface", "light", "background", "pixels")]
)
MARKER = np.dtype([("cell", "3i4"), ("inside", "3f4"), ("colour", "4f4")])
_USE = wgpu.BufferUsage
_TEX = wgpu.TextureUsage
_DEVICE = None


def device():
    """The GPU, shared by all scenes."""
    global _DEVICE
    if _DEVICE is None:
        try:
            adapter = wgpu.gpu.request_adapter_sync(power_preference="high-performance")
        except Exception as error:
            raise RuntimeError(f"no GPU for the viewer: {error}") from None
        if adapter is None:
            raise RuntimeError("no GPU for the viewer")
        limits = {
            k: adapter.limits[k]
            for k in ("max-buffer-size", "max-storage-buffer-binding-size", "max-texture-dimension-2d")
        }
        _DEVICE = adapter.request_device_sync(required_limits=limits)
    return _DEVICE


class Drawing:
    """Buffers, pipelines and images of one scene."""

    def __init__(self):
        self.device = device()
        self.uniform = self.device.create_buffer(size=SETTINGS.itemsize, usage=_USE.UNIFORM | _USE.COPY_DST)
        self.palette = self.device.create_buffer(size=512 * 16, usage=_USE.STORAGE | _USE.COPY_DST)
        self.points = self.lines = None
        self.count = {"points": 0, "lines": 0}
        self.cells = None
        self.size = None
        self._bound = None
        module = self.device.create_shader_module(code=SHADER.read_text())
        self.module = module
        depth = dict(format="depth32float", depth_write_enabled=True, depth_compare="greater")
        attributes = [
            dict(format="sint32x3", offset=0, shader_location=0),
            dict(format="float32x3", offset=12, shader_location=1),
            dict(format="float32x4", offset=24, shader_location=2),
        ]
        targets = [dict(format="rgba8unorm"), dict(format="r32float")]
        only = [dict(binding=0, visibility=wgpu.ShaderStage.VERTEX | wgpu.ShaderStage.FRAGMENT, buffer={})]
        self.front_layout = self.device.create_bind_group_layout(entries=only)
        layout = self.device.create_pipeline_layout(bind_group_layouts=[self.front_layout])
        self.front = {}
        for kind, topology, step in (
            ("points", "triangle-strip", "instance"),
            ("lines", "line-list", "vertex"),
        ):
            name = kind[:-1]
            self.front[kind] = self.device.create_render_pipeline(
                layout=layout,
                vertex=dict(
                    module=module,
                    entry_point=f"{name}_vertex",
                    buffers=[dict(array_stride=MARKER.itemsize, step_mode=step, attributes=attributes)],
                ),
                primitive=dict(topology=topology),
                depth_stencil=depth,
                fragment=dict(module=module, entry_point=f"{name}_fragment", targets=targets),
            )
        self.front_group = self.device.create_bind_group(
            layout=self.front_layout, entries=[dict(binding=0, resource=dict(buffer=self.uniform))]
        )
        both = wgpu.ShaderStage.FRAGMENT
        entries = [dict(binding=0, visibility=both, buffer={})]
        entries += [
            dict(binding=i, visibility=both, buffer=dict(type="read-only-storage")) for i in range(1, 5)
        ]
        entries += [
            dict(binding=i, visibility=both, texture=dict(sample_type="unfilterable-float")) for i in (5, 6)
        ]
        self.cell_layout = self.device.create_bind_group_layout(entries=entries)
        layout = self.device.create_pipeline_layout(bind_group_layouts=[self.cell_layout])
        average = dict(src_factor="constant", dst_factor="one-minus-constant", operation="add")
        self.follow = {}
        for kind, target in (
            ("picture", dict(format="rgba16float", blend=dict(color=average, alpha=average))),
            ("numbers", dict(format="rgba32float")),
        ):
            self.follow[kind] = self.device.create_render_pipeline(
                layout=layout,
                vertex=dict(module=module, entry_point="whole_vertex"),
                fragment=dict(module=module, entry_point="cells_fragment", targets=[target]),
            )
        self.copies = {}
        self.sampler = self.device.create_sampler(mag_filter="linear", min_filter="linear")

    def _buffer(self, array, usage):
        data = np.ascontiguousarray(array)
        most = self.device.limits["max-storage-buffer-binding-size"]
        if data.nbytes > most:
            raise MemoryError(f"this GPU takes at most {most / 1e9:.1f} GB in one array; show fewer cells")
        return self.device.create_buffer_with_data(data=data, usage=usage)

    def set_tree(self, roots, child):
        self.tree = [self._buffer(a.astype(np.int32).ravel(), _USE.STORAGE) for a in (roots, child)]
        self._bound = None

    def set_values(self, values):
        self.values = self._buffer(values.astype(np.float32), _USE.STORAGE)
        self._bound = None

    def set_palette(self, colours, curve):
        data = np.zeros((512, 4), np.float32)
        data[:256, :3], data[256:, 0] = colours, curve
        self.device.queue.write_buffer(self.palette, 0, data)

    def set_markers(self, kind, markers):
        self.count[kind] = len(markers)
        setattr(self, kind, self._buffer(markers, _USE.VERTEX) if len(markers) else None)

    def resize(self, width, height):
        most = self.device.limits["max-texture-dimension-2d"]
        if not (0 < width <= most and 0 < height <= most):
            raise ValueError(f"images can have up to {most} pixels along each side")
        if self.size == (width, height):
            return
        self.size = width, height
        make = self.device.create_texture
        use = _TEX.RENDER_ATTACHMENT | _TEX.TEXTURE_BINDING | _TEX.COPY_SRC
        shape = (width, height, 1)
        self.colour = make(size=shape, format="rgba8unorm", usage=use)
        self.ahead = make(size=shape, format="r32float", usage=use)
        self.depth = make(size=shape, format="depth32float", usage=use)
        self.picture = make(size=shape, format="rgba16float", usage=use)
        self.numbers = None
        self._bound = None

    def _groups(self):
        if self._bound is None:
            buffers = [self.uniform, *self.tree, self.values, self.palette]
            entries = [dict(binding=i, resource=dict(buffer=b)) for i, b in enumerate(buffers)]
            entries += [
                dict(binding=5, resource=self.colour.create_view()),
                dict(binding=6, resource=self.ahead.create_view()),
            ]
            self._bound = self.device.create_bind_group(layout=self.cell_layout, entries=entries)
        return self._bound

    def draw(self, settings, frames=0, numbers=False):
        """Add one image to the average of ``frames`` earlier ones."""
        self.device.queue.write_buffer(self.uniform, 0, settings.tobytes())
        if numbers and self.numbers is None:
            use = _TEX.RENDER_ATTACHMENT | _TEX.COPY_SRC
            self.numbers = self.device.create_texture(size=(*self.size, 1), format="rgba32float", usage=use)
        encoder = self.device.create_command_encoder()
        clear = dict(load_op="clear", store_op="store", clear_value=(0, 0, 0, 0))
        stage = encoder.begin_render_pass(
            color_attachments=[
                dict(view=self.colour.create_view(), **clear),
                dict(view=self.ahead.create_view(), **clear),
            ],
            depth_stencil_attachment=dict(
                view=self.depth.create_view(),
                depth_clear_value=0.0,
                depth_load_op="clear",
                depth_store_op="store",
            ),
        )
        stage.set_bind_group(0, self.front_group)
        for kind in ("lines", "points"):
            if self.count[kind]:
                stage.set_pipeline(self.front[kind])
                stage.set_vertex_buffer(0, getattr(self, kind))
                if kind == "points":
                    stage.draw(4, self.count[kind])
                else:
                    stage.draw(self.count[kind])
        stage.end()
        target = self.numbers if numbers else self.picture
        load = "load" if frames and not numbers else "clear"
        stage = encoder.begin_render_pass(
            color_attachments=[
                dict(view=target.create_view(), load_op=load, store_op="store", clear_value=(0, 0, 0, 0))
            ]
        )
        stage.set_pipeline(self.follow["numbers" if numbers else "picture"])
        stage.set_bind_group(0, self._groups())
        share = 1.0 / (frames + 1)
        stage.set_blend_constant((share, share, share, share))
        stage.draw(3)
        stage.end()
        self.device.queue.submit([encoder.finish()])

    def copy_to(self, texture):
        """Show the picture on a window, stretched to its size."""
        if texture.format not in self.copies:
            self.copies[texture.format] = self.device.create_render_pipeline(
                layout="auto",
                vertex=dict(module=self.module, entry_point="copy_vertex"),
                fragment=dict(
                    module=self.module, entry_point="copy_fragment", targets=[dict(format=texture.format)]
                ),
            )
        pipeline = self.copies[texture.format]
        group = self.device.create_bind_group(
            layout=pipeline.get_bind_group_layout(0),
            entries=[
                dict(binding=0, resource=self.picture.create_view()),
                dict(binding=1, resource=self.sampler),
            ],
        )
        encoder = self.device.create_command_encoder()
        stage = encoder.begin_render_pass(
            color_attachments=[
                dict(view=texture.create_view(), load_op="clear", store_op="store", clear_value=(0, 0, 0, 1))
            ]
        )
        stage.set_pipeline(pipeline)
        stage.set_bind_group(0, group)
        stage.draw(3)
        stage.end()
        self.device.queue.submit([encoder.finish()])

    def read(self, numbers=False):
        """The image as (height, width, 4) floats, first row at the top."""
        texture, kind = (self.numbers, np.float32) if numbers else (self.picture, np.float16)
        width, height = self.size
        row = width * 4 * np.dtype(kind).itemsize
        data = self.device.queue.read_texture(
            dict(texture=texture), dict(bytes_per_row=row, rows_per_image=height), (width, height, 1)
        )
        return np.frombuffer(data, kind).reshape(height, width, 4).astype(np.float32)
