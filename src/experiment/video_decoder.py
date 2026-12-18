"""Pure-Python ctypes wrapper around system FFmpeg (libavformat/libavcodec/libavutil)
for lossless frame-by-frame decoding of H.264 MP4 TEM movies without external CLI tools.

Compatible with FFmpeg 4.2 ABI (libavformat.so.58, libavcodec.so.58, libavutil.so.56).
"""

from __future__ import annotations

import ctypes
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np


class LibAVVideoDecoder:
    """Decode MP4/H.264 video frames directly into NumPy arrays via libav*.so."""

    # Verified offsets for FFmpeg 4.2 (Ubuntu 20.04 x86_64: avf 58.29, avc 58.54, avu 56.31)
    _AVFORMAT_STREAMS_OFFSET = 48
    _AVSTREAM_CODECPAR_OFFSET = 0xD0
    _AVPACKET_STREAM_INDEX_OFFSET = 36
    _AVFRAME_DATA_OFFSET = 0
    _AVFRAME_LINESIZE_OFFSET = 64
    _AVFRAME_WIDTH_OFFSET = 104
    _AVFRAME_HEIGHT_OFFSET = 108
    _AVFRAME_FORMAT_OFFSET = 116  # 112 is nb_samples, 116 is format; verified dynamically

    def __init__(self) -> None:
        self.avf = ctypes.CDLL("libavformat.so.58")
        self.avc = ctypes.CDLL("libavcodec.so.58")
        self.avu = ctypes.CDLL("libavutil.so.56")

        self.avf.avformat_open_input.argtypes = [
            ctypes.POINTER(ctypes.c_void_p),
            ctypes.c_char_p,
            ctypes.c_void_p,
            ctypes.c_void_p,
        ]
        self.avf.avformat_open_input.restype = ctypes.c_int

        self.avf.avformat_find_stream_info.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        self.avf.avformat_find_stream_info.restype = ctypes.c_int

        self.avf.av_find_best_stream.argtypes = [
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_void_p),
            ctypes.c_int,
        ]
        self.avf.av_find_best_stream.restype = ctypes.c_int

        self.avf.av_read_frame.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        self.avf.av_read_frame.restype = ctypes.c_int

        self.avf.avformat_close_input.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
        self.avf.avformat_close_input.restype = None

        self.avc.avcodec_alloc_context3.argtypes = [ctypes.c_void_p]
        self.avc.avcodec_alloc_context3.restype = ctypes.c_void_p

        self.avc.avcodec_parameters_to_context.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        self.avc.avcodec_parameters_to_context.restype = ctypes.c_int

        self.avc.avcodec_open2.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
        self.avc.avcodec_open2.restype = ctypes.c_int

        self.avc.avcodec_send_packet.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        self.avc.avcodec_send_packet.restype = ctypes.c_int

        self.avc.avcodec_receive_frame.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
        self.avc.avcodec_receive_frame.restype = ctypes.c_int

        self.avc.av_packet_alloc.argtypes = []
        self.avc.av_packet_alloc.restype = ctypes.c_void_p

        self.avc.av_packet_unref.argtypes = [ctypes.c_void_p]
        self.avc.av_packet_unref.restype = None

        self.avc.av_packet_free.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
        self.avc.av_packet_free.restype = None

        self.avc.avcodec_free_context.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
        self.avc.avcodec_free_context.restype = None

        self.avu.av_frame_alloc.argtypes = []
        self.avu.av_frame_alloc.restype = ctypes.c_void_p

        self.avu.av_frame_free.argtypes = [ctypes.POINTER(ctypes.c_void_p)]
        self.avu.av_frame_free.restype = None

    def decode_video(
        self,
        video_path: str | Path,
        frame_indices: Optional[set] = None,
        return_rgb: bool = False,
    ) -> Tuple[Dict[int, np.ndarray], Dict[str, object]]:
        """Decode all frames (or a subset of 0-based frame indices) from an MP4 file.

        Returns
        -------
        frames : dict[int, np.ndarray]
            Mapping from 0-based frame index to uint8 array of shape (H, W) for
            luma-only (`return_rgb=False`) or (H, W, 3) for RGB (`return_rgb=True`).
        meta : dict
            Video width, height, total_frames, chroma_deviation_max.
        """
        path_bytes = str(Path(video_path)).encode("utf-8")
        fmt_ctx = ctypes.c_void_p(0)
        if self.avf.avformat_open_input(ctypes.byref(fmt_ctx), path_bytes, None, None) != 0:
            raise RuntimeError(f"Failed to open video: {video_path}")

        cctx = ctypes.c_void_p(0)
        pkt = ctypes.c_void_p(0)
        frm = ctypes.c_void_p(0)

        try:
            if self.avf.avformat_find_stream_info(fmt_ctx, None) < 0:
                raise RuntimeError(f"Failed to read stream info: {video_path}")

            codec_ptr = ctypes.c_void_p(0)
            sidx = self.avf.av_find_best_stream(
                fmt_ctx, 0, -1, -1, ctypes.byref(codec_ptr), 0
            )
            if sidx < 0:
                raise RuntimeError(f"No video stream found in {video_path}")

            streams_pp = ctypes.c_void_p.from_address(
                fmt_ctx.value + self._AVFORMAT_STREAMS_OFFSET
            )
            stream_p = ctypes.c_void_p.from_address(streams_pp.value + 8 * sidx)
            codecpar_p = ctypes.c_void_p.from_address(
                stream_p.value + self._AVSTREAM_CODECPAR_OFFSET
            )

            cctx = ctypes.c_void_p(self.avc.avcodec_alloc_context3(codec_ptr))
            if self.avc.avcodec_parameters_to_context(cctx, codecpar_p) < 0:
                raise RuntimeError("avcodec_parameters_to_context failed")
            if self.avc.avcodec_open2(cctx, codec_ptr, None) != 0:
                raise RuntimeError("avcodec_open2 failed")

            pkt = ctypes.c_void_p(self.avc.av_packet_alloc())
            frm = ctypes.c_void_p(self.avu.av_frame_alloc())

            frames: Dict[int, np.ndarray] = {}
            idx = 0
            width = 0
            height = 0
            max_chroma_dev = 0

            def _extract_frame(frame_idx: int) -> None:
                nonlocal width, height, max_chroma_dev
                w = ctypes.c_int.from_address(frm.value + self._AVFRAME_WIDTH_OFFSET).value
                h = ctypes.c_int.from_address(frm.value + self._AVFRAME_HEIGHT_OFFSET).value
                width, height = w, h
                if frame_indices is not None and frame_idx not in frame_indices:
                    return

                data_ptrs = (ctypes.c_uint64 * 3).from_address(
                    frm.value + self._AVFRAME_DATA_OFFSET
                )
                linesizes = (ctypes.c_int * 3).from_address(
                    frm.value + self._AVFRAME_LINESIZE_OFFSET
                )

                y_buf = (ctypes.c_uint8 * (h * linesizes[0])).from_address(data_ptrs[0])
                y_plane = np.ctypeslib.as_array(y_buf).reshape(h, linesizes[0])[:, :w].copy()

                if return_rgb:
                    ch, cw = h // 2, w // 2
                    u_buf = (ctypes.c_uint8 * (ch * linesizes[1])).from_address(data_ptrs[1])
                    v_buf = (ctypes.c_uint8 * (ch * linesizes[2])).from_address(data_ptrs[2])
                    u_sub = np.ctypeslib.as_array(u_buf).reshape(ch, linesizes[1])[:, :cw]
                    v_sub = np.ctypeslib.as_array(v_buf).reshape(ch, linesizes[2])[:, :cw]
                    dev = int(
                        max(
                            np.max(np.abs(u_sub.astype(np.int16) - 128)),
                            np.max(np.abs(v_sub.astype(np.int16) - 128)),
                        )
                    )
                    if dev > max_chroma_dev:
                        max_chroma_dev = dev
                    u_up = np.repeat(np.repeat(u_sub, 2, axis=0), 2, axis=1)[:h, :w].astype(
                        np.float32
                    )
                    v_up = np.repeat(np.repeat(v_sub, 2, axis=0), 2, axis=1)[:h, :w].astype(
                        np.float32
                    )
                    # TV-range (16-235) YUV420p -> full-range RGB (BT.709)
                    yf = (y_plane.astype(np.float32) - 16.0) * (255.0 / 219.0)
                    uf = (u_up - 128.0) * (255.0 / 224.0)
                    vf = (v_up - 128.0) * (255.0 / 224.0)
                    r = np.clip(yf + 1.5748 * vf, 0, 255).astype(np.uint8)
                    g = np.clip(yf - 0.1873 * uf - 0.4681 * vf, 0, 255).astype(np.uint8)
                    b = np.clip(yf + 1.8556 * uf, 0, 255).astype(np.uint8)
                    frames[frame_idx] = np.stack([r, g, b], axis=-1)
                else:
                    # Convert TV-range luma (16..235) cleanly to float-preserving uint8 or keep raw Y
                    frames[frame_idx] = y_plane

            while self.avf.av_read_frame(fmt_ctx, pkt) >= 0:
                stream_index = ctypes.c_int.from_address(
                    pkt.value + self._AVPACKET_STREAM_INDEX_OFFSET
                ).value
                if stream_index == sidx:
                    if self.avc.avcodec_send_packet(cctx, pkt) == 0:
                        while self.avc.avcodec_receive_frame(cctx, frm) == 0:
                            _extract_frame(idx)
                            idx += 1
                self.avc.av_packet_unref(pkt)

            # Flush remaining buffered frames
            self.avc.avcodec_send_packet(cctx, None)
            while self.avc.avcodec_receive_frame(cctx, frm) == 0:
                _extract_frame(idx)
                idx += 1

            meta = {
                "video_path": str(video_path),
                "width": width,
                "height": height,
                "total_frames": idx,
                "max_chroma_deviation_from_128": max_chroma_dev,
            }
            return frames, meta
        finally:
            if frm.value:
                self.avu.av_frame_free(ctypes.byref(frm))
            if pkt.value:
                self.avc.av_packet_free(ctypes.byref(pkt))
            if cctx.value:
                self.avc.avcodec_free_context(ctypes.byref(cctx))
            if fmt_ctx.value:
                self.avf.avformat_close_input(ctypes.byref(fmt_ctx))
