#!/usr/bin/env python3
"""Draws StarGen's ring graphics. Needs Python 3 with numpy and Pillow.

    python3 tools/ring_graphics/make_ring_graphics.py

It writes a texture for Celestia (celestia/textures/medres/stargen-rings-*.png)
and a picture for the web pages (ref/Rings-*.png) for each of the ring_looks in
rings.cpp. Nothing is copied from existing graphics: the real rings are drawn
from published tables of where each ring is and how much light it stops, and the
others are made up from random numbers. The numbers are fixed by the name of the
rings, so running this again draws the same pictures.

A texture is a line from the inner to the outer edge. Celestia uses its alpha as
the share of light that the rings stop, which is 1 - exp(-optical depth).
"""

import os
import zlib

import numpy as np
from PIL import Image

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
TEXTURES = os.path.join(ROOT, "celestia", "textures", "medres")
PICTURES = os.path.join(ROOT, "ref")

SAMPLES = 2048
PICTURE_WIDTH = 400
THIN_RING_PIXELS = 3
PICTURE_HEIGHT = 0.3  # of its width; RING_PICTURE_HEIGHT in display.cpp

# Colors of thick and thin parts. Saturn's rings are tan because they reflect
# less blue (Filacchione et al. 2013, arXiv:1301.6611), those of Uranus are
# nearly neutral and dark, and dust and bare rock are reddish. How bright they
# are is our choice: really dark rings would be black on a black sky.
ICE = ((0.93, 0.86, 0.74), (0.55, 0.50, 0.44))
DARK = ((0.50, 0.48, 0.46), (0.42, 0.40, 0.38))
ROCK = ((0.66, 0.52, 0.41), (0.48, 0.38, 0.31))
DUST = ((0.86, 0.62, 0.46), (0.80, 0.55, 0.40))
THIN_RINGS_GAIN = 1.7  # Celestia hardly shows narrow and faint rings without it


def smooth_noise(random, count, points):
    """Noise from -1 to 1 with about this many bumps."""
    knots = random.uniform(-1, 1, points + 3)
    x = np.linspace(0, points, count)
    i = x.astype(int)
    t = x - i
    t = t * t * (3 - 2 * t)
    return knots[i] * (1 - t) + knots[i + 1] * t


def ripples(random, count, start=12, octaves=6):
    """Detail at several sizes, like the ringlets of Saturn's rings."""
    total = np.zeros(count)
    for octave in range(octaves):
        total += smooth_noise(random, count, start * 2 ** octave) * 0.75 ** octave
    return total / 2.2


def soft_box(x, low, high, edge):
    """1 between low and high, 0 outside, with edges this soft."""
    return np.clip((x - low) / edge + 0.5, 0, 1) * np.clip((high - x) / edge + 0.5, 0, 1)


def add_ringlet(depth, x, center, width, optical_depth):
    """A ring too narrow for the texture is drawn at least three samples wide."""
    width = max(width, 3.0 * (x[1] - x[0]))
    np.maximum(depth, optical_depth * soft_box(x, center - width / 2, center + width / 2, x[1] - x[0]), out=depth)


def color_by_depth(colors, depth, detail):
    thick, thin = (np.array(color) for color in colors)
    share = np.clip(depth / 0.6, 0, 1)[:, None]
    return np.clip((thin + (thick - thin) * share) * (1 + 0.16 * detail[:, None]), 0, 1)


def brighter(colors):
    """The same colors, brighter, but not so bright that they turn white."""
    gain = min(THIN_RINGS_GAIN, 0.95 / max(map(max, colors)))
    return tuple(tuple(part * gain for part in color) for color in colors)


def broad(random, colors):
    """Regions of different thickness, with ringlets and a few gaps."""
    x = np.linspace(0, 1, SAMPLES)
    regions = random.integers(4, 7)
    edges = np.sort(random.uniform(0.12, 0.95, regions - 1))
    edges = np.concatenate(([0], edges, [1]))
    levels = np.exp(random.uniform(np.log(0.35), np.log(2.2), regions))
    levels[0] = random.uniform(0.08, 0.2)
    if regions > 4:
        levels[random.integers(2, regions - 1)] = random.uniform(0.06, 0.15)
    detail = ripples(random, SAMPLES)
    depth = np.zeros(SAMPLES)
    for low, high, level in zip(edges[:-1], edges[1:], levels):
        depth += level * soft_box(x, low, high, 0.006)
    depth *= np.exp(0.9 * detail)
    for _ in range(random.integers(2, 6)):
        center = random.uniform(0.2, 0.97)
        width = random.uniform(0.002, 0.012)
        depth *= 1 - soft_box(x, center - width / 2, center + width / 2, 0.0012)
    depth = np.clip(depth, 0, 3) * soft_box(x, 0.004, 0.996, 0.006)
    return 1 - np.exp(-depth), color_by_depth(colors, depth, detail)


def narrow(random, colors):
    """Separate thin rings, the outermost one the widest."""
    x = np.linspace(0, 1, SAMPLES)
    depth = 0.02 * soft_box(x, 0.01, 0.99, 0.02) * (1 + smooth_noise(random, SAMPLES, 14))
    count = random.integers(6, 12)
    centers = np.sort(random.uniform(0.02, 0.90, count))
    for center in centers:
        add_ringlet(depth, x, center, random.uniform(0.005, 0.012), random.uniform(0.3, 1.2))
    add_ringlet(depth, x, 0.985, random.uniform(0.012, 0.022), random.uniform(1.2, 2.0))
    return 1 - np.exp(-depth), color_by_depth(brighter(colors), depth, np.zeros(SAMPLES))


def faint(random, colors):
    """Sheets of dust and a few thin rings, much less transparent than real."""
    x = np.linspace(0, 1, SAMPLES)
    alpha = np.zeros(SAMPLES)
    for _ in range(random.integers(1, 3)):
        center = random.uniform(0.1, 0.8)
        width = random.uniform(0.10, 0.20)
        alpha += 0.14 * soft_box(x, center - width / 2, center + width / 2, 0.03)
    for center in random.uniform(0.05, 0.9, random.integers(2, 5)):
        add_ringlet(alpha, x, center, random.uniform(0.006, 0.010), random.uniform(0.3, 0.45))
    add_ringlet(alpha, x, 0.985, 0.012, 0.5)
    alpha *= soft_box(x, 0.003, 0.997, 0.004)
    return alpha, color_by_depth(brighter(colors), alpha * 1.2, np.zeros(SAMPLES))


def dusty(random, colors):
    """A smooth haze with a brighter main ring, much less transparent than real."""
    x = np.linspace(0, 1, SAMPLES)
    center = random.uniform(0.25, 0.6)
    width = random.uniform(0.05, 0.12)
    alpha = 0.16 * np.exp(-(((x - center) / width) ** 2) / 2)
    alpha += 0.07 * np.clip((x / center), 0, 1) ** 2 * np.clip((1 - x) / (1 - center), 0, 1)
    alpha *= 1 + 0.15 * smooth_noise(random, SAMPLES, 30)
    alpha *= soft_box(x, 0.02, 0.98, 0.04)
    return alpha, color_by_depth(colors, alpha * 3, np.zeros(SAMPLES))


def single(random, colors):
    x = np.linspace(0, 1, SAMPLES)
    detail = ripples(random, SAMPLES, 4, 4)
    depth = 0.5 * soft_box(x, 0.06, 0.94, 0.1) * (1 + 0.3 * detail)
    return 1 - np.exp(-depth), color_by_depth(colors, depth * 1.5, detail)


# Real rings: inner edge, outer edge (km) and optical depth, from the tables of
# the PDS Ring-Moon Systems Node (https://pds-rings.seti.org).

SATURN_EDGES = (66900.0, 140612.0)
SATURN_REGIONS = (
    (66900, 74491, 0.012, 0.012),   # D ring, really 0.00001 to 0.001
    (74491, 84000, 0.06, 0.12),     # C ring, thicker towards the outside
    (84000, 91975, 0.10, 0.28),
    (91975, 99000, 1.1, 1.5),       # B ring
    (99000, 104000, 1.8, 3.5),
    (104000, 110000, 2.5, 3.8),
    (110000, 116500, 2.0, 3.0),
    (116500, 117500, 1.5, 2.0),
    (117930, 122050, 0.08, 0.14),   # Cassini Division
    (122050, 124500, 0.9, 0.7),     # A ring
    (124500, 133000, 0.5, 0.45),
    (133000, 136770, 0.55, 0.6),
)
SATURN_GAPS = (
    (77748, 77926), (87343, 87610), (88686, 88723), (118188, 118284),
    (118590, 118628), (118930, 118967), (119845, 120086), (120231, 120244),
    (133423, 133745), (136487, 136522),
)
SATURN_RINGLETS = (
    (77867, 77890, 2.0), (87480, 87539, 2.0), (88702, 88719, 1.0),
    (90138, 90200, 0.6), (117806, 117824, 1.5), (118234, 118263, 0.1),
    (120037, 120078, 1.0), (140150, 140290, 0.1),   # the last is the F ring
)


def saturn(random):
    count = 2 * SAMPLES
    x = np.linspace(*SATURN_EDGES, count)
    detail = ripples(random, count, 16, 7)
    depth = np.zeros(count)
    for low, high, first, last in SATURN_REGIONS:
        level = first + (last - first) * np.clip((x - low) / (high - low), 0, 1)
        strength = 0.6 if high <= 122050 else 0.18
        depth += level * np.exp(strength * detail) * soft_box(x, low, high, 40)
    for low, high in SATURN_GAPS:
        depth *= 1 - soft_box(x, low, high, x[1] - x[0])
    for low, high, optical_depth in SATURN_RINGLETS:
        add_ringlet(depth, x, (low + high) / 2, high - low, optical_depth)
    return 1 - np.exp(-depth), color_by_depth(ICE, depth, detail)


URANUS_EDGES = (37850.0, 51300.0)
URANUS_RINGS = (   # middle, width, optical depth
    (41838, 1.53, 0.3), (42234, 2.28, 0.5), (42571, 2.33, 0.3), (44718, 8.46, 0.4),
    (45661, 9.49, 0.3), (47176, 1.6, 0.4), (47201, 40, 0.02), (47627, 2.15, 0.3),
    (48300, 4.6, 0.5), (50024, 2.3, 0.1), (51149, 58.1, 1.4),
)


def uranus(random):
    count = 2 * SAMPLES
    x = np.linspace(*URANUS_EDGES, count)
    depth = 0.005 * soft_box(x, 37850, 41350, 400) + 0.003 * soft_box(x, 41350, 50100, 400)
    for center, width, optical_depth in URANUS_RINGS:
        # Only epsilon is wide enough to see, so the others are drawn 70 km wide,
        # and epsilon 160 km
        add_ringlet(depth, x, center, 160 if width == 58.1 else 70, max(optical_depth, 0.25))
    return 1 - np.exp(-depth), color_by_depth(brighter(DARK), depth, np.zeros(count))


NEPTUNE_EDGES = (41000.0, 63200.0)


def neptune(random):
    x = np.linspace(*NEPTUNE_EDGES, SAMPLES)
    alpha = 0.12 * soft_box(x, 41000, 43000, 500)                     # Galle
    alpha += 0.11 * soft_box(x, 53200, 57200, 200)                    # Lassell
    add_ringlet(alpha, x, 53200, 180, 0.40)                           # Le Verrier
    add_ringlet(alpha, x, 57200, 160, 0.25)                           # Arago
    add_ringlet(alpha, x, 62933, 200, 0.50)                           # Adams
    return alpha, color_by_depth(brighter(DARK), alpha * 1.2, np.zeros(SAMPLES))


JUPITER_EDGES = (100000.0, 221900.0)


def jupiter(random):
    x = np.linspace(*JUPITER_EDGES, SAMPLES)
    alpha = 0.06 * np.clip((x - 100000) / 22400, 0, 1) * soft_box(x, 100000, 122400, 2000)   # halo
    alpha += 0.22 * soft_box(x, 122400, 129100, 1200)                 # main ring
    alpha += 0.035 * soft_box(x, 129100, 181350, 2000)                # Amalthea's ring
    alpha += 0.02 * soft_box(x, 129100, 221900, 3000)                 # Thebe's ring
    return alpha, color_by_depth(DUST, alpha * 2.5, np.zeros(SAMPLES))


# name: how to draw it, inner edge / outer edge. Keep in step with rings.cpp.
LOOKS = {
    "jupiter": (jupiter, JUPITER_EDGES[0] / JUPITER_EDGES[1]),
    "saturn": (saturn, SATURN_EDGES[0] / SATURN_EDGES[1]),
    "uranus": (uranus, URANUS_EDGES[0] / URANUS_EDGES[1]),
    "neptune": (neptune, NEPTUNE_EDGES[0] / NEPTUNE_EDGES[1]),
}


def made_up(shape, colors):
    return lambda random: shape(random, colors)


for material, colors, shape, ratios in (
        ("ice-broad", ICE, broad, (0.55, 0.62, 0.50, 0.68, 0.58)),
        ("dark-broad", DARK, broad, (0.60, 0.68)),
        ("rock-broad", ROCK, broad, (0.60, 0.68, 0.55)),
        ("ice-narrow", ICE, narrow, (0.75, 0.68)),
        ("dark-narrow", DARK, narrow, (0.80, 0.72, 0.66)),
        ("rock-narrow", ROCK, narrow, (0.78, 0.70)),
        ("dark-faint", DARK, faint, (0.65, 0.72, 0.60)),
        ("rock-faint", ROCK, faint, (0.65, 0.72)),
        ("dust", DUST, dusty, (0.50, 0.62, 0.56))):
    for number, ratio in enumerate(ratios, 1):
        LOOKS[material + str(number)] = (made_up(shape, colors), ratio)
LOOKS["ice-single"] = (made_up(single, ICE), 0.97)
LOOKS["dark-single"] = (made_up(single, DARK), 0.97)


def draw_picture(alpha, color, inner_to_outer, thin):
    """The rings seen from an angle, with the space for the planet left empty."""
    across = 4  # points per pixel
    down = 12   # more, because the rings are squeezed in that direction
    width = PICTURE_WIDTH * across
    height = round(PICTURE_WIDTH * PICTURE_HEIGHT) * down
    x = (np.arange(width) + 0.5) * 2 / width - 1
    y = (np.arange(height) + 0.5) * 2 / height - 1
    radius = np.hypot(x[None, :], y[:, None])
    count = len(alpha)
    pixel = count * 2 / PICTURE_WIDTH / (1 - inner_to_outer)  # in samples
    if thin:
        # Make thin rings wide enough to survive when the picture is shown smaller
        reach = min(round(THIN_RING_PIXELS * pixel / 2), count // 40)
        padded = np.pad(np.arange(count), reach, "edge")
        windows = np.lib.stride_tricks.sliding_window_view(padded, 2 * reach + 1)
        best = windows[np.arange(count), alpha[windows].argmax(axis=1)]
        alpha, color = alpha[best], color[best]
    # Light crosses the rings at this angle, so it meets more of them
    alpha = 1 - (1 - alpha) ** (1 / PICTURE_HEIGHT)
    position = (radius - inner_to_outer) / (1 - inner_to_outer) * (count - 1)
    inside = (position >= 0) & (position <= count - 1)
    index = np.clip(position, 0, count - 1).astype(int)
    image_alpha = np.where(inside, alpha[index], 0)
    image = np.dstack([color[index] * image_alpha[..., None], image_alpha])
    image = image.reshape(height // down, down, width // across, across, 4).mean(axis=(1, 3))
    image[..., :3] /= np.maximum(image[..., 3:], 1e-6)
    return image


def save(image, path):
    Image.fromarray((np.clip(image, 0, 1) * 255 + 0.5).astype(np.uint8), "RGBA").save(path, optimize=True)


def main():
    os.makedirs(TEXTURES, exist_ok=True)
    for name, (draw, inner_to_outer) in LOOKS.items():
        alpha, color = draw(np.random.Generator(np.random.PCG64(zlib.crc32(name.encode()))))
        save(np.column_stack([color, alpha])[None], os.path.join(TEXTURES, "stargen-rings-" + name + ".png"))
        save(draw_picture(alpha, color, inner_to_outer, "broad" not in name and name != "saturn"), os.path.join(PICTURES, "Rings-" + name + ".png"))


if __name__ == "__main__":
    main()
