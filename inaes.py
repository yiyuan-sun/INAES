"""Numerical routines used by the sequential INAES notebook."""
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

BOUNDS = np.full(20, 0.25)
BOUNDS[2::3] = np.arctan(0.25)


def random_geometry(rng, count):
    return rng.uniform(-BOUNDS, BOUNDS, (count, 20))


def with_duration(geometry, duration):
    return np.column_stack((np.full(len(geometry), duration), geometry))


def simulate(inputs, directory, executable):
    matlab = shutil.which(str(executable))
    if not matlab:
        raise FileNotFoundError(f"Set MATLAB to your MATLAB executable: {executable}")
    directory.mkdir(parents=True, exist_ok=False)
    savemat(directory / 'inputs.mat', {'inputs': inputs})
    env = os.environ.copy()
    env['MATLABPATH'] = str(Path(__file__).resolve().parent / 'matlab') + os.pathsep + env.get('MATLABPATH', '')
    with (directory / 'matlab.log').open('w') as log:
        result = subprocess.run([matlab, '-batch', 'run_batch'], cwd=directory,
                                env=env, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"MATLAB failed. See {directory / 'matlab.log'}")
    strain, stress = [], []
    for row, design in enumerate(inputs, 1):
        case = loadmat(directory / f'case{row}.mat')
        np.testing.assert_array_equal(case['input_design'][0], design)
        for name, output in [('strain', strain), ('stress', stress)]:
            curve = case[name].ravel()
            if curve.shape != (100,) or not np.isfinite(curve).all():
                raise ValueError(f"Invalid {name} in {directory}/case{row}.mat")
            output.append(curve)
    return np.stack(strain), np.stack(stress)


def efficiency(stress, strain):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.abs(np.trapz(stress, strain, axis=-1) /
                      (stress.max(axis=-1) * strain[..., -1]))


def geometry_penalty(geometry):
    """Test edge lengths and interior angles on both columns of the repeating cell."""
    rows = len(geometry)
    vx = np.zeros((rows, 9))
    vy = np.zeros_like(vx)
    vx[:, 1:8] = geometry[:, 0::3]
    vy[:, 1:8] = geometry[:, 1::3]
    left_y = np.zeros((rows, 8))
    right_y = np.zeros_like(left_y)
    mid_y = (vy[:, 1:7] + vy[:, 2:8]) / 2
    mid_x = (vx[:, 1:7] + vx[:, 2:8]) / 2
    tangent = np.tan(geometry[:, 2::3])
    left_y[:, 1:7] = mid_y + tangent * (-0.5 - mid_x)
    right_y[:, 1:7] = mid_y + tangent * (0.5 - mid_x)
    bad = np.zeros(rows, dtype=bool)
    for sign, left, right in [(1, left_y, right_y), (-1, right_y, left_y)]:
        up = np.stack((sign * vx[:, 1:], 0.5 + vy[:, 1:]), axis=-1)
        down = np.stack((sign * vx[:, :-1], vy[:, :-1] - 0.5), axis=-1)
        lpt = np.stack((np.full_like(left, -0.5), left), axis=-1)
        rpt = np.stack((np.full_like(right, 0.5), right), axis=-1)
        edges = np.stack((up - rpt, lpt - up, down - lpt, rpt - down), axis=2)
        length = np.linalg.norm(edges, axis=-1)
        adjacent = np.roll(edges, -1, axis=2)
        dot = -(edges * adjacent).sum(axis=-1)
        cutoff = np.cos(3.141592 / 4) * length * np.roll(length, -1, axis=2)
        bad |= ((length < 0.2) | (dot > cutoff)).any(axis=(1, 2))
    return bad


def features(inputs, shared):
    return inputs if shared else inputs[:, 1:]


def train(inputs, stress, shared, epochs):
    from tensorflow import keras
    network = keras.Sequential([
        keras.layers.Input(shape=(21 if shared else 20,)),
        keras.layers.Dense(200, activation='relu', kernel_initializer='normal'),
        *[keras.layers.Dense(200, activation='relu') for _ in range(3)],
        keras.layers.Dense(100),
    ])
    network.compile(optimizer=keras.optimizers.Adam(1e-3), loss='mse')
    network.fit(features(inputs, shared), stress, epochs=epochs, batch_size=8,
                validation_split=0.1, verbose=0)
    return network


def search(model, duration, history, strain, stress, shared, first, rng,
           generations=15, keep=50, max_parents=100, descendants=5000, random_count=8000):
    """Search geometry at a single fixed duration with the current network."""
    mask = history[:, 0] == duration
    grid = strain[mask].mean(axis=0) if mask.any() else strain.mean(axis=0)
    ranked = np.argsort((1 - efficiency(stress[mask], strain[mask])) ** 2)
    parents = history[mask][ranked[:max_parents], 1:]
    parent_count = len(parents) or max_parents
    unseen_duration = not mask.any()
    for generation in range(generations):
        if len(parents):
            indices = np.arange(descendants - len(parents)) % len(parents)
            children = np.clip(parents[indices] + rng.uniform(-0.075, 0.075, (len(indices), 20)),
                               -BOUNDS, BOUNDS)
            pool = np.vstack((parents, children, random_geometry(rng, random_count)))
        else:
            pool = random_geometry(rng, descendants + random_count)
        designs = with_duration(pool, duration)
        curves = model.predict(features(designs, shared), batch_size=256, verbose=0)
        predicted = efficiency(curves, grid)
        score = np.where(np.isfinite(predicted), (1 - predicted)**2, np.inf)
        for start in range(0, len(pool), 512):
            group = slice(start, start + 512)
            score[group] += geometry_penalty(pool[group])
        order = np.argsort(score, kind='stable')
        if first:
            # The first shared search uses the final 19 geometry coordinates.
            # After its first generation the transfer search uses all 20.
            selected = []
            skip_first = shared and not (unseen_duration and generation > 0)
            coordinates = pool[:, 1:] if skip_first else pool
            for index in order:
                if selected and np.any(np.linalg.norm(coordinates[selected] - coordinates[index], axis=1) < 0.3):
                    continue
                selected.append(index)
                if len(selected) == parent_count:
                    break
            order[:len(selected)] = selected
        parents = pool[order[:parent_count]]
    best = order[:keep]
    return designs[best], predicted[best]
