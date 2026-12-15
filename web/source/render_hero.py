"""Generate the guide's illustrative black hole using NumPy, SciPy and Pillow.

Run "python render_hero.py [path/to/black-hole.webp]". Requires about 1 GiB RAM.
The light paths are Schwarzschild null geodesics. The disk, stars, emissivity,
beaming, glow and colors are stylized. This decorative image is independent of
the project's quantum Hamiltonian and is not a measurement.
"""
from math import cos, pi, radians, sin
from pathlib import Path
import sys

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

EXTENT = 25.5  # screen width in units of GM/c^2
D_PHI = 0.008
B_MIN = 0.01
B_STEP = 0.0005


def trajectories():
    """Tabulate u = GM/(c^2 r) at each orbital angle phi and impact parameter b.

    For a null geodesic in its own orbital plane and G = c = M = 1,
    u'' = 3u^2 - u. Start at infinity, u(0)=0, u'(0)=1/b.
    Use RK4 until the ray escapes or passes the horizon (u = 1/2).
    """
    b = np.arange(B_MIN, 17.00025, B_STEP)
    track = np.empty((1376, len(b)), np.float32)
    u, v = np.zeros_like(b), 1 / b

    def acceleration(u):
        return u * (3 * u - 1)

    for i in range(len(track)):
        track[i] = u
        # A small buffer inside the horizon keeps the last interpolated step smooth.
        follow = (u < 0.55) & (u >= 0)
        t = u + 0.5 * D_PHI * v
        w = v + 0.5 * D_PHI * acceleration(u)
        t2 = u + 0.5 * D_PHI * w
        w2 = v + 0.5 * D_PHI * acceleration(t)
        t3 = u + D_PHI * w2
        w3 = v + D_PHI * acceleration(t2)
        dv = (acceleration(u) + 2 * acceleration(t)
              + 2 * acceleration(t2) + acceleration(t3))
        u = np.where(follow, u + D_PHI / 6 * (v + 2*w + 2*w2 + w3), u)
        v = np.where(follow, v + D_PHI / 6 * dv, v)
    return track


def disk_texture():
    """Generate streaks and knots on a periodic (log radius, azimuth) grid."""
    h, w = 3072, 1024
    rng = np.random.default_rng(8149)
    y, x = np.mgrid[0:h, 0:w].astype('f')

    def field(n, m, radius=y):
        g = rng.standard_normal(size=(n, m), dtype='f')
        return ndi.map_coordinates(g, (radius * (n/h), x * (m/w)),
                                   order=3, mode='grid-wrap')

    warp = (field(19, 5)*11 + field(40, 11)*3
            + field(130, 24)*1.3 + field(500, 100)*0.3)
    s = y + warp
    vein = (field(70, 3, s)*0.4 + field(250, 6, s)*0.34 + field(620, 10, s)*0.32
            + field(1420, 19, s)*0.28 + field(2900, 31, s)*0.23)
    body = (field(11, 7)*0.34 + field(33, 12, s)*0.3 + field(77, 32, s)*0.2
            + field(212, 56, s)*0.17 + field(877, 170, s)*0.12)
    sparks = field(1220, 390)*0.2
    z = y + warp*0.18
    rings = field(181, 1, z)*0.14 + field(740, 1, z)*0.23 + field(3110, 1, z)*0.1
    return vein + body + sparks + rings


def smooth(x, low, high):
    a = np.clip((x - low) / (high - low), 0, 1)
    return a*a*(3 - 2*a)


def radial(r):
    return (1 - smooth(r, 15, 37)) * smooth(r, 4.43, 5.08) * (5/r)**4.75


def gaussian(r, center, width):
    return np.exp(-((r - center)/width)**2)


def coordinates(h, w, start, end):
    y, x = np.mgrid[start:end, 0:w].astype('f')
    x = (x + 0.5 - w/2)*EXTENT/w
    y = (h/2 - y - 0.5)*EXTENT/w
    return x, y, np.sqrt(x**2 + y**2)


def render(w=2820):
    """Trace rays from the screen through up to four crossings of the disk."""
    track, texture = trajectories(), disk_texture()
    h = int(w * 27/40)
    image = np.zeros((h, w), np.float32)
    roll, elevation = radians(12), radians(5)
    for j in range(0, h, 200):
        X, Y, b = coordinates(h, w, j, min(j + 200, h))
        x = (X*cos(roll) + Y*sin(roll))/b
        y = (Y*cos(roll) - X*sin(roll))/b
        # Rays and disk lie in planes intersecting along one line. Successive
        # intersections are separated by pi in the ray's orbital plane.
        phi = np.arctan2(sin(elevation), -cos(elevation)*y)
        angle = np.arctan2(np.cos(phi)/cos(elevation), np.sin(phi)*x)
        px = np.zeros_like(b)
        for i in [3, 2, 1, 0]:
            coords = ((phi + i*pi)/D_PHI, (b - B_MIN)*(1/B_STEP))
            u = ndi.map_coordinates(track, coords, order=1, cval=-1)
            hit = (u > 1/37) & (u < 1/4.35)
            r = 1 / u[hit]
            a = angle[hit] + i*pi
            lr = np.log(r*0.25)
            texcoords = (lr*(texture.shape[0]/2.52),
                         (a + lr*3.3)*texture.shape[1]/(2*pi))
            t = ndi.map_coordinates(texture, texcoords, order=1, mode='grid-wrap')
            doppler = 1/(1 + 0.70*b[hit]*x[hit]/r**1.5)
            boost = 1 + 3/(0.4 + np.abs(y[hit])*9)
            intensity = radial(r)*doppler**2.5*np.exp(0.98*t)*boost
            px[hit] += intensity * [1, 0.23, 0.20, 0.11][i]
        # Accentuate the critical curve b = 3 sqrt(3).
        px += 0.55*gaussian(b, 5.201, 0.017) + 0.12*gaussian(b, 5.202, 0.037)
        image[j:j+len(y)] = px
    return image


def blur(img, ratio):
    p = img.shape[1]*ratio
    shrink = max(1, int(p/3))
    if shrink == 1:
        return ndi.gaussian_filter(img, p)
    a = Image.fromarray(img)
    small = a.resize((a.width//shrink, a.height//shrink), Image.Resampling.BOX)
    im = ndi.gaussian_filter(np.asarray(small), p/shrink)
    return np.asarray(Image.fromarray(im).resize(a.size, Image.Resampling.BICUBIC))


def grade(img):
    """Add stars, optical bloom and a gold-to-ivory palette."""
    h, w = img.shape
    rng = np.random.default_rng(2821)
    b = coordinates(h, w, 0, h)[2]
    sh = smooth(b, 5.18, 5.26)
    atten = 0.02 + 0.98*smooth(b, 3.8, 6.8)
    bg = np.array([5, 9, 16], dtype='f')/255
    stars = np.zeros((h, w), dtype='f')
    idx = rng.integers([0, 0], [h, w], size=(1700, 2))
    stars[idx[:, 0], idx[:, 1]] = rng.uniform(0, 1, len(idx))**3*1.75
    stars = ndi.gaussian_filter(stars, w/2200)*(0.8*(w/1000)**2)
    base = sh[..., None]*(bg + np.array([0.78, 0.86, 1], dtype='f')*stars[..., None])
    spread = (img*0.7 + blur(img, 0.00062)*0.28 + blur(img, 0.002)*0.14
              + blur(img, 0.009)*0.09)
    haze = 0.95*blur(img, 0.031) + 0.35*blur(img, 0.084)
    spread += 0.115*haze*atten
    red = 1 - np.exp(-3.2*spread**0.82)
    green = 1 - np.exp(-1.65*spread**0.91)
    blue = 1 - np.exp(-0.8*spread**1.05)
    p = np.stack([red, green, blue], axis=2)
    linear = base + p*(1 - base)
    linear += rng.standard_normal((h, w, 1), dtype='f')*0.005
    return Image.fromarray((np.clip(linear, 0, 1)*255 + 0.5).astype('uint8'))


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("black-hole.webp")
    im = grade(render()).resize((2000, 1350), Image.Resampling.LANCZOS)
    im.save(path, format='WEBP', quality=89, method=6)

