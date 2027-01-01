# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""The three mice of Figure 1, drawn from curves written out below.

Units are hundredths of an inch on a 130 by 88 canvas, the mouse facing right.
"""
import numpy as np
from matplotlib.patches import Ellipse, PathPatch, Polygon
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

LINE, COAT, WARM, GREY = "#1f1f21", "#fdf6ec", "#f3e1cd", "#bdb6b3"
SKIN, SKIN_SHADE = "#f2cfc5", "#c9988c"
FOOD, FOOD_SHADE, FOOD_GLOW = "#d3a14f", "#a87830", "#edc988"
BOWLS = {"orange": ("#c75d0a", "#9c4706", "#e59455"), "blue": ("#6f9cc6", "#4b779f", "#a9c7e2"),
         "grey": ("#a3adb8", "#7c8793", "#d3d9df")}


def curve(points, closed=False, n=24):
    """A smooth curve through the points (centripetal Catmull-Rom)."""
    p = np.asarray(points, float)
    p = np.vstack([p[-1], p, p[:2]]) if closed else np.vstack([2 * p[0] - p[1], p, 2 * p[-1] - p[-2]])
    out = []
    for a, b, c, d in zip(p[:-3], p[1:-2], p[2:-1], p[3:]):
        t = np.cumsum([0] + [max(np.hypot(*(v - u)), 1e-9) ** 0.5 for u, v in ((a, b), (b, c), (c, d))])
        x = np.linspace(t[1], t[2], n, endpoint=False)[:, None]
        mix = lambda u, v, i, j: (t[j] - x) / (t[j] - t[i]) * u + (x - t[i]) / (t[j] - t[i]) * v
        ab, bc, cd = mix(a, b, 0, 1), mix(b, c, 1, 2), mix(c, d, 2, 3)
        out.append(mix(mix(ab, bc, 0, 2), mix(bc, cd, 1, 3), 1, 2))
    if not closed:
        out.append(p[-2:-1])
    return np.vstack(out)


class Pen:
    """Draws shapes given in the canvas units at a place and scale on the axes."""

    def __init__(self, ax, left, bottom, scale, z):
        self.ax, self.z, self.scale = ax, z, scale
        self.place = Affine2D().scale(scale).translate(left, bottom) + ax.transData

    def width(self, w):
        return w * self.scale * 72

    def fill(self, xy, face, edge=None, lw=0.0, clip=None, alpha=1.0):
        self.z += 0.001
        patch = Polygon(xy, closed=True, facecolor=face, edgecolor=edge or "none", alpha=alpha,
                        lw=self.width(lw), joinstyle="round", transform=self.place, zorder=self.z)
        self.ax.add_patch(patch)
        if clip is not None:
            patch.set_clip_path(Path(clip), self.place)

    def line(self, xy, colour=LINE, lw=1.1, clip=None, alpha=1.0):
        self.z += 0.001
        art, = self.ax.plot(*np.asarray(xy).T, color=colour, lw=self.width(lw), alpha=alpha,
                            solid_capstyle="round", solid_joinstyle="round", transform=self.place,
                            zorder=self.z)
        if clip is not None:
            art.set_clip_path(Path(clip), self.place)

    def brush(self, xy, start, end, colour=LINE, clip=None, alpha=1.0):
        """A stroke whose width runs from start to end."""
        xy = np.asarray(xy, float)
        d = np.gradient(xy, axis=0)
        normal = np.c_[-d[:, 1], d[:, 0]] / np.maximum(np.hypot(*d.T), 1e-9)[:, None]
        half = np.linspace(start, end, len(xy))[:, None] / 2
        shape = np.vstack([xy + normal * half, (xy - normal * half)[::-1]])
        self.fill(shape, colour, clip=clip, alpha=alpha)


def oval(x, y, w, h, angle=0, n=60, start=0, stop=360):
    t, r = np.radians(np.linspace(start, stop, n)), np.radians(angle)
    u, v = w / 2 * np.cos(t), h / 2 * np.sin(t)
    return np.c_[x + u * np.cos(r) - v * np.sin(r), y + u * np.sin(r) + v * np.cos(r)]


def hairs(pen, line, seed, count, length=4.2, lean=12, width=0.95, colour=LINE, alpha=1.0, clip=None, inset=0.0):
    """Tapering hairs laid along a line, each leaning a little off it. They make the soft outline."""
    rng = np.random.default_rng(seed)
    line = np.asarray(line, float)
    d = np.gradient(line, axis=0)
    heading = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))
    for i in np.linspace(0, len(line) - 1, count):
        k = int(round(i))
        a = heading[k] + np.radians(lean + rng.normal(0, 5))
        n = length * rng.uniform(0.7, 1.25)
        off = np.array([-np.sin(heading[k]), np.cos(heading[k])]) * (inset + rng.normal(0, 0.12))
        t = np.linspace(0, 1, 7)
        bend = np.c_[np.cos(a - 0.22 * t), np.sin(a - 0.22 * t)]
        pen.brush(line[k] + off + bend * (n * t)[:, None] - bend[0] * n * 0.25, width, 0.08, colour, clip, alpha)


def fur(pen, body, seed, flow):
    """The coat: cream, a warm shade low down, and faint hairs lying along the flow."""
    pen.fill(body, COAT)
    low, high = body[:, 1].min(), body[:, 1].max()
    for k in range(9):
        pen.fill(np.vstack([oval(60, low - 2.5 - 0.6 * k, 90, 17 - 1.3 * k)]), "#d8cabb", alpha=0.07, clip=body)
    rng = np.random.default_rng(seed)
    spots = rng.uniform(body.min(0), body.max(0), (1500, 2))
    for x, y in spots[Path(body).contains_points(spots)][:520]:
        a = np.radians(flow(x, y) + rng.normal(0, 8))
        n, t = rng.uniform(1.6, 3.4), np.linspace(0, 1, 5)
        pen.brush(np.c_[x + n * t * np.cos(a), y + n * t * np.sin(a)], 0.42, 0.08, WARM, body, rng.uniform(0.5, 1.0))


def foot(pen, x, y, length, height):
    """A pink foot pointing right, with four toes."""
    shape = curve([(x, y + height * 0.72), (x + length * 0.38, y + height), (x + length * 0.74, y + height * 0.90),
                   (x + length * 0.95, y + height * 0.55), (x + length, y + height * 0.12), (x + length * 0.92, y - height * 0.10),
                   (x + length * 0.84, y + height * 0.04), (x + length * 0.76, y - height * 0.18), (x + length * 0.66, y - height * 0.04),
                   (x + length * 0.55, y - height * 0.14), (x + length * 0.25, y + height * 0.22)], closed=True)
    pen.fill(shape, SKIN, LINE, 0.8)
    for k, (a, b) in enumerate(((0.845, 0.66), (0.67, 0.50))):
        pen.line(curve([(x + length * a, y + height * 0.04), (x + length * (a - 0.05), y + height * 0.34), (x + length * b, y + height * 0.55)]), LINE, 0.55)


def tail(pen):
    """From the rump back to the left, round, and forward under the body to a fine tip."""
    spine = curve([(28, 18.4), (20, 16.6), (11, 13.8), (4.6, 9.8), (4.4, 5.2), (10.5, 2.8), (21, 2.6), (31, 2.4), (39, 0.4)])
    n = len(spine)
    wide = np.interp(np.linspace(0, 1, n), (0, 0.45, 0.8, 1), (5.4, 4.2, 2.2, 0.3))
    d = np.gradient(spine, axis=0)
    out = np.c_[-d[:, 1], d[:, 0]] / np.hypot(*d.T)[:, None] * wide[:, None] / 2
    pen.fill(np.vstack([spine + out, (spine - out)[::-1]]), SKIN, LINE, 0.85)
    for i in range(5, int(n * 0.75), 3):
        pen.line([spine[i] - out[i] * 0.75, spine[i] - out[i] * 0.05], SKIN_SHADE, 0.22, alpha=0.7)


def bowl(pen, x, colour, pellets, w=41.5, h=14.6, y=2.6):
    """A dish seen slightly from above, holding the pellets."""
    base, dark, light = BOWLS[colour]
    top, deep = y + h, 7.6
    under = oval(x, y + 1.2, w * 1.19, 7.0, start=360, stop=180)
    side = np.vstack([oval(x, top, w, deep, start=180, stop=360), under])
    pen.fill(side, base, LINE, 1.05)
    for k in range(8):
        pen.fill(np.vstack([oval(x, top, w, deep, start=292 + 7 * k, stop=360), oval(x, y + 1.2, w * 1.19, 7.0, start=360, stop=292 + 7 * k)]),
                 dark, alpha=0.11, clip=side)
    for k in (0.20, 0.235, 0.80, 0.83, 0.855):
        pen.line([(x + (k - 0.5) * w * 0.99, top - 5.0), (x + (k - 0.5) * w * 1.12, y + 0.6)], dark if k > 0.5 else light, 0.35, alpha=0.5, clip=side)
    pen.fill(oval(x, top, w, deep), base, LINE, 1.05)
    pen.fill(oval(x, top + 0.1, w * 0.95, deep * 0.90), light)
    pen.fill(oval(x, top + 0.2, w * 0.86, deep * 0.72), dark, LINE, 0.8)
    front = oval(x, top + 0.2, w * 0.86, deep * 0.72, start=180, stop=360)
    room = np.vstack([front, [(x + w / 2, top + 22), (x - w / 2, top + 22)]])
    for px, py, r in pellets:
        cx, cy = x + px, top + py
        ball = oval(cx, cy, 2.25 * r, 1.75 * r)
        pen.fill(ball, FOOD, LINE, 0.6, clip=room)
        pen.fill(oval(cx + 0.2 * r, cy - 0.62 * r, 1.9 * r, 0.9 * r), FOOD_SHADE, alpha=0.35, clip=ball)
        pen.fill(oval(cx - 0.35 * r, cy + 0.36 * r, 0.8 * r, 0.42 * r, 15), FOOD_GLOW, alpha=0.9)
    pen.fill(np.vstack([front, oval(x, top + 0.1, w * 0.95, deep * 0.90, start=360, stop=180)]), light)
    pen.line(front, LINE, 0.85)


def capsule(pen, x, y, colour, length=27, width=11.5, angle=42):
    place = Affine2D().rotate_deg(angle).translate(x, y)
    half, r = length / 2, width / 2
    right = np.vstack([[(0, -r)], oval(half - r, 0, width, width, start=-90, stop=90), [(0, r)]])
    base, dark, light = BOWLS[colour]
    for shape, face, low in ((right * (-1, 1), "#f5ece1", "#cdbfb0"), (right, base, dark)):
        edge = place.transform(shape)
        pen.fill(edge, face)
        pen.fill(place.transform(shape * (1, 0.5) - (0, r * 0.52)), low, alpha=0.45, clip=edge)
    pen.fill(place.transform(oval(half * 0.42, r * 0.50, length * 0.30, width * 0.15)), "white", alpha=0.8)
    pen.fill(place.transform(oval(-half * 0.46, r * 0.52, length * 0.26, width * 0.12)), "white", alpha=0.9)
    pen.line(place.transform([(0, -r), (0, r)]), LINE, 0.6)
    pen.fill(place.transform(np.vstack([right, (right * (-1, 1))[::-1]])), "none", LINE, 1.1)


def near_ear(pen, x, y, size, turn, seed, fold):
    """The near ear: a cream rim, pink inside, hairs along its inner edge, and the fold beside it."""
    put = lambda p: Affine2D().scale(size).rotate_deg(turn).translate(x, y).transform(np.asarray(p, float))
    rim = curve(put([(3.6, -9.2), (-2.2, -7.4), (-6.4, -2.0), (-6.6, 4.0), (-3.0, 8.4), (2.2, 8.4), (5.8, 4.6), (7.2, -1.2), (6.4, -6.6)]), closed=True)
    pink = curve(put([(4.4, -7.6), (-1.0, -5.8), (-4.8, -1.4), (-4.9, 3.4), (-2.0, 6.6), (2.2, 6.2), (4.9, 2.6), (6.0, -2.4), (5.7, -6.4)]), closed=True)
    pen.fill(rim, COAT)
    pen.fill(pink, SKIN)
    rng = np.random.default_rng(seed)
    for k in np.linspace(0, 1, 15):
        root = put([(5.9 - 0.2 * k, 1.2 - 7.4 * k)])[0]
        tip = put([(5.9 - rng.uniform(2.8, 4.6), 2.6 - 6.0 * k + rng.uniform(-0.4, 0.8))])[0]
        mid = (root + tip) / 2 + (0.2, 0.5)
        pen.brush(curve([root, mid, tip], n=6), 0.62, 0.06, "#8d6a62" if k < 0.55 else "#4c3d3b", pink, 0.75)
    edge = curve(put([(5.2, -9.8), (3.4, -9.3), (-2.2, -7.5), (-6.5, -2.0), (-6.7, 4.0), (-3.0, 8.5), (2.2, 8.5), (5.9, 4.6), (7.3, -1.2), (6.9, -6.8)]))
    pen.line(edge, LINE, 1.0)
    pen.brush(curve(fold), 1.0, 0.25)


def whisker(pen, a, b, sag, colour="#6b6867", width=0.45):
    a, b = np.asarray(a, float), np.asarray(b, float)
    t = np.linspace(0, 1, 16)[:, None]
    pen.brush(a + (b - a) * t + np.array([0, sag]) * 4 * t * (1 - t), width, 0.08, colour)


def shadow(pen, x, y, w):
    for k in range(6):
        pen.fill(oval(x, y, w - 5 * k, 5.2 - 0.6 * k), "#8c8c8c", alpha=0.045)


def haunch(pen, body, seed):
    """The thigh's edge and the hairs over the rump."""
    edge = curve([(46.5, 38.5), (52.4, 32.6), (55.2, 25.0), (54.2, 16.8), (50.0, 11.4)])
    for k in range(5):
        pen.fill(np.vstack([edge[18:], edge[18:][::-1] + (4.2 - 0.7 * k, 0.4)]), "#c9b9aa", alpha=0.055, clip=body)
    hairs(pen, edge[:30], seed, 7, 3.6, -8, 0.5, GREY)
    hairs(pen, edge[26:], seed + 1, 26, 3.0, -9, 0.75)
    rump = curve([(29.5, 42), (26.8, 34), (27.2, 25), (31.0, 17)])
    for j in range(4):
        hairs(pen, rump + (1.9 * j, 0.4 * j), seed + 2 + j, 9 - j, 5.0, 4, 0.5, GREY, 0.8 - 0.14 * j, body)
    hairs(pen, curve([(35, 14.5), (41, 13), (47, 13.6)]), seed + 7, 9, 2.8, 64, 0.45, GREY, 0.8, body)


def front_leg(pen, back, front, seed):
    """The near front leg, filled over the body and edged at the back and the front."""
    back, front = curve(back), curve(front)
    pen.fill(np.vstack([back, front[::-1]]), COAT)
    hairs(pen, back[:44], seed, 9, 3.0, 8, 0.6, GREY)
    hairs(pen, back[30:], seed + 1, 15, 2.6, 7, 0.8)
    hairs(pen, front, seed + 2, 16, 2.4, -6, 0.75)


PILE_LOW = [(-12.2, 0.2, 2.6), (-8.0, 1.5, 2.7), (4.2, 2.9, 2.9), (9.4, 1.9, 2.8), (13.2, 0.2, 2.4), (-3.2, 1.3, 2.9), (2.4, 0.7, 3.0),
            (-9.6, -1.4, 2.7), (-4.0, -1.8, 2.8), (1.6, -2.0, 2.8), (7.4, -1.5, 2.9)]
PILE_HIGH = [(-9.0, 3.6, 2.7), (-3.2, 4.8, 2.8), (3.0, 4.9, 2.8), (8.6, 3.5, 2.8), (-12.6, 1.0, 2.6), (12.6, 1.0, 2.6), (-6.2, 2.0, 2.9), (0.0, 2.6, 2.9),
             (6.0, 1.9, 2.9), (-10.2, -1.0, 2.7), (-4.6, -1.5, 2.8), (1.0, -1.7, 2.9), (6.8, -1.5, 2.8), (11.4, -0.8, 2.5)]
SCRAPS = [(-4.8, -0.9, 2.9), (1.8, -1.1, 2.8)]


def eating(pen, colour, pellets, pill):
    """Muzzle down in the bowl, eye open."""
    shadow(pen, 52, 9.4, 62)
    tail(pen)
    bowl(pen, 106, colour, pellets)
    far = curve([(88.6, 53.0), (87.6, 58.6), (90.4, 62.8), (94.9, 61.8), (98.4, 56.8), (99.3, 50.8), (98.0, 45.8)])
    pen.fill(far, SKIN, LINE, 1.0)
    for k in range(6):
        pen.brush([(93.4 + 0.8 * k, 48.2 - 0.2 * k), (94.2 + 0.7 * k, 51.2), (94.4 + 0.6 * k, 54.6 - 0.5 * k)], 0.3, 0.06, SKIN_SHADE)
    back = [(25.2, 18.5), (22.4, 27), (23.0, 36), (26.4, 45), (32.6, 53), (41.0, 59.6), (50.5, 63.2), (60.5, 63.6), (69.0, 61.6), (76.5, 59.0)]
    face = [(84.5, 56.2), (91.5, 52.2), (97.8, 46.9), (102.4, 40.0), (104.8, 32.6), (105.4, 25.6), (104.6, 20.8), (102.0, 18.8), (98.4, 18.8),
            (94.5, 18.6), (89.0, 19.1), (83.5, 19.4), (78.5, 18.8)]
    belly = [(74.0, 16.8), (67.0, 13.4), (58.5, 11.6), (50.0, 10.4), (41.0, 9.4), (32.0, 10.6), (27.4, 14.0)]
    body = curve(back + face + belly, closed=True)
    fur(pen, body, 4, lambda x, y: 192 - 0.8 * (60 - x) * (x < 60) + 0.55 * (y - 35))
    haunch(pen, body, 11)
    n = 24
    pen.line(body[: n * 9], LINE, 0.55)
    hairs(pen, body[: n * 9][::-1], 21, 96, 3.7, -1.0, 0.85, inset=-0.1)
    hairs(pen, body[6: n * 9][::-1], 26, 40, 3.4, 7, 0.5, "#6b6664", 0.7, body, 0.5)
    pen.line(body[n * 9: n * 19], LINE, 1.0)
    hairs(pen, body[n * 10: n * 13][::-1], 22, 16, 2.2, -6, 0.7)
    hairs(pen, body[n * 19: n * 23], 23, 26, 3.4, 10, 0.85)
    hairs(pen, curve([(92, 20.0), (84, 21.3), (77, 22.0)]), 24, 12, 4.0, 16, 0.5, "#57514f")
    pen.line(body[n * 24: n * 30], LINE, 0.55)
    hairs(pen, body[n * 24: n * 29 + 12], 25, 46, 2.8, 5, 0.85)
    for k, (x, y) in enumerate(((79.0, 36.4), (79.6, 33.4), (80.4, 30.4), (81.6, 27.8))):
        for j in range(3):
            pen.brush([(x + 1.6 - j * 0.8, y - j * 0.7), (x - 0.4 - j, y + 0.2 - j * 0.7), (x - 2.8 - j, y + 0.7 - j * 0.7)], 0.45, 0.06, "#8d8886", None, 0.75)
    front_leg(pen, [(56.6, 25.6), (59.4, 18.8), (64.8, 13.4), (70.6, 10.2)], [(78.6, 20.4), (76.4, 17.8), (76.4, 15.2), (78.6, 13.2)], 31)
    foot(pen, 69.4, 9.0, 11.8, 4.5)
    foot(pen, 40.0, 8.0, 19.6, 4.9)
    near_ear(pen, 75.0, 48.8, 1.0, 8, 41, [(74.8, 57.8), (79.6, 57.2), (83.3, 53.4), (85.4, 48.7)])
    eye = oval(92.4, 32.0, 5.0, 5.4)
    pen.fill(eye, "#101012", LINE, 0.4)
    pen.fill(oval(92.5, 30.7, 2.8, 1.7), "#2a2a2f")
    pen.fill(oval(92.8, 33.0, 1.25, 1.2), "white")
    pen.fill(curve([(101.0, 20.4), (101.6, 22.3), (103.8, 22.7), (105.1, 21.8), (104.6, 20.2), (102.6, 19.2)], closed=True), SKIN)
    pen.line(body[n * 14: n * 18], LINE, 1.0)
    pen.brush(curve([(100.9, 21.6), (100.8, 20.3), (102.0, 19.3)]), 0.85, 0.6)
    for a, b, sag in (((95.0, 23.6), (82.6, 27.8), 1.0), ((94.2, 22.8), (79.6, 23.8), 0.5), ((96.4, 21.6), (86.6, 23.4), 0.5)):
        whisker(pen, a, b, sag, LINE, 0.42)
    for a, b, sag in (((105.6, 27.0), (115.0, 38.6), 1.3), ((105.7, 26.0), (117.6, 32.2), 1.2), ((105.6, 25.0), (114.6, 26.6), 0.6)):
        whisker(pen, a, b, sag)
    if pill:
        capsule(pen, 27.5, 68.5, pill)


def off_food(pen, colour, pellets, pill):
    """Head raised from a full bowl, eye closed."""
    shadow(pen, 50, 9.4, 62)
    tail(pen)
    bowl(pen, 103.0, colour, pellets, 44.0)
    foot(pen, 57.0, 12.0, 9.0, 3.0)
    far = curve([(65.4, 66.0), (64.4, 70.2), (67.8, 72.6), (72.8, 71.4), (77.8, 67.6), (80.4, 64.6)])
    pen.fill(far, SKIN, LINE, 1.0)
    for k in range(5):
        pen.brush([(73.8 + 0.9 * k, 66.2 - 0.3 * k), (72.0 + 0.9 * k, 67.6)], 0.3, 0.06, SKIN_SHADE)
    back = [(25.6, 18.5), (22.2, 27), (22.6, 36), (26.0, 45), (32.0, 53), (40.2, 59.6), (49.5, 63.2), (58.0, 64.6), (67.0, 65.8), (75.5, 65.9)]
    face = [(83.5, 64.3), (91.0, 60.4), (97.4, 54.8), (102.0, 49.9), (102.6, 47.2), (100.5, 44.6), (96.2, 42.2), (91.0, 40.4), (85.8, 38.2), (81.2, 34.6)]
    belly = [(77.2, 29.8), (72.0, 25.0), (66.0, 14.8), (57.0, 11.8), (48.0, 10.4), (40.0, 9.4), (31.4, 10.8), (27.4, 14.0)]
    body = curve(back + face + belly, closed=True)
    fur(pen, body, 7, lambda x, y: 196 - 0.8 * (60 - x) * (x < 60) + 0.35 * (y - 45))
    haunch(pen, body, 51)
    n = 24
    pen.line(body[: n * 9], LINE, 0.55)
    hairs(pen, body[: n * 9][::-1], 61, 96, 3.7, -1.0, 0.85, inset=-0.1)
    hairs(pen, body[6: n * 9][::-1], 66, 40, 3.4, 7, 0.5, "#6b6664", 0.7, body, 0.5)
    pen.line(body[n * 9: n * 18], LINE, 1.0)
    hairs(pen, body[n * 9: n * 11][::-1], 62, 9, 2.0, -6, 0.65)
    pen.line(body[n * 18: n * 22], LINE, 0.6)
    hairs(pen, body[n * 17 + 12: n * 22], 63, 34, 3.4, 12, 0.9)
    hairs(pen, curve([(88, 41.0), (82.6, 37.8), (78.4, 33.4), (74.4, 28.8)]), 64, 20, 3.0, 2, 0.45, "#8a8482", 0.8, body)
    pen.line(body[n * 22: n * 28], LINE, 0.55)
    hairs(pen, body[n * 22: n * 28], 65, 46, 2.8, 5, 0.85)
    front_leg(pen, [(56.0, 28.4), (57.8, 21.4), (60.8, 14.8), (65.2, 10.4)], [(72.6, 26.4), (70.6, 21.6), (70.2, 16.8), (72.4, 13.6)], 71)
    foot(pen, 64.4, 9.0, 11.8, 4.5)
    foot(pen, 39.0, 8.0, 19.6, 4.9)
    for k in range(6):
        pen.brush([(64.4 + 1.3 * k, 51.4 - 0.5 * k), (60.4 + 1.3 * k, 50.6 - 0.6 * k)], 0.45, 0.06, GREY)
    near_ear(pen, 66.2, 59.4, 0.97, 38, 81, [(72.4, 64.1), (75.8, 62.4), (78.0, 60.2), (79.3, 57.4)])
    pen.fill(curve([(83.2, 54.5), (86.4, 54.3), (90.2, 54.7), (89.4, 53.6), (86.8, 53.0), (84.4, 53.5)], closed=True), LINE)
    pen.brush([(84.4, 53.9), (82.6, 54.2)], 0.5, 0.1)
    pen.brush([(89.4, 54.2), (91.0, 55.0)], 0.5, 0.1)
    for a, b in (((84.0, 57.2), (85.8, 57.8)), ((86.4, 57.8), (88.0, 58.4)), ((88.4, 58.4), (89.8, 59.4))):
        pen.brush([a, b], 0.4, 0.1, "#8d8886")
    pen.fill(curve([(98.8, 48.5), (99.4, 50.4), (101.4, 50.0), (102.4, 48.2), (101.6, 46.5), (100.2, 47.0)], closed=True), SKIN)
    pen.line(body[n * 11: n * 16], LINE, 1.0)
    pen.brush(curve([(98.6, 49.2), (99.0, 47.9), (100.4, 47.2), (100.8, 45.8)]), 0.8, 0.5)
    pen.line(curve([(100.8, 45.1), (97.6, 43.9), (94.4, 43.4), (91.0, 43.5)]), LINE, 0.7)
    for a, b in (((103.0, 48.8), (110.4, 50.0)), ((102.8, 47.0), (110.0, 45.0)), ((102.0, 45.2), (107.0, 41.0)), ((100.0, 43.8), (102.4, 38.0)),
                 ((98.0, 42.6), (98.6, 36.2)), ((96.6, 42.2), (94.8, 35.6))):
        whisker(pen, a, b, 0.4, "#a9a6a5", 0.36)
    if pill:
        capsule(pen, 28.5, 72.0, pill)


MICE = {"eating": lambda p: eating(p, "orange", PILE_LOW, "orange"), "off_food": lambda p: off_food(p, "blue", PILE_HIGH, "blue"),
        "restricted": lambda p: eating(p, "grey", SCRAPS, None)}
SIZE = (1.34, 0.85)


def draw(ax, name, left, bottom, z=3.0):
    """Draw one mouse with its bowl, the lower left corner of its canvas at (left, bottom)."""
    MICE[name](Pen(ax, left, bottom, 0.01, z))
