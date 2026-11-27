from pathlib import Path

import starfile

from tomography_python_programs.import_tilt_series import import_tilt_series_from_serial_em


def _write_mdoc(path: Path, name: str, tilt_angles):
    lines = ['PixelSpacing = 1.0', f'ImageFile = {name}.mrc', 'ImageSize = 64 64', '']
    for i, angle in enumerate(tilt_angles):
        lines += [
            f'[ZValue = {i}]',
            f'TiltAngle = {angle}',
            'ExposureDose = 3.0',
            'NumSubFrames = 6',
            f'SubFramePath = D:\\frames\\{name}_{i + 1:03d}_{angle}.tif',
            f'DateTime = 2024-10-01 20:{10 + i:02d}:00',
            '',
        ]
    path.write_text('\n'.join(lines))


def _make_project(root: Path):
    (root / 'mdoc').mkdir()
    (root / 'frames').mkdir()
    tilt_series = {'TS_01': [0.0, 3.0], 'TS_02': [0.0, -3.0, 3.0]}
    for name, angles in tilt_series.items():
        _write_mdoc(root / 'mdoc' / f'{name}.mdoc', name, angles)
        for i, angle in enumerate(angles):
            (root / 'frames' / f'{name}_{i + 1:03d}_{angle}.tif').touch()
    return tilt_series


def _run_import(prefix=''):
    import_tilt_series_from_serial_em(
        tilt_image_movie_pattern='frames/*.tif',
        mdoc_file_pattern='mdoc/*.mdoc',
        output_directory=Path('Import'),
        nominal_tilt_axis_angle=85.0,
        nominal_pixel_size=1.0,
        voltage=300.0,
        spherical_aberration=2.7,
        amplitude_contrast=0.1,
        optics_group_name='og',
        prefix=prefix,
        pipeline_control=None,
    )


def _movie_names(star_file: Path):
    return [Path(p).name for p in starfile.read(star_file)['rlnMicrographMovieName']]


def test_skipped_mdoc_does_not_shift_later_tilt_series(tmp_path, monkeypatch):
    """An mdoc without movies is skipped; the others keep their own metadata."""
    monkeypatch.chdir(tmp_path)
    _make_project(tmp_path)
    # sorts between TS_01.mdoc and TS_02.mdoc and lists TS_01's movies
    _write_mdoc(tmp_path / 'mdoc' / 'TS_01_override.mdoc', 'TS_01', [0.0, 3.0])

    _run_import()

    global_df = starfile.read('Import/tilt_series.star')
    assert list(global_df['rlnTomoName']) == ['TS_01', 'TS_02']
    assert _movie_names('Import/tilt_series/TS_01.star') == [
        'TS_01_001_0.0.tif', 'TS_01_002_3.0.tif'
    ]
    assert _movie_names('Import/tilt_series/TS_02.star') == [
        'TS_02_001_0.0.tif', 'TS_02_002_-3.0.tif', 'TS_02_003_3.0.tif'
    ]


def test_prefix_keeps_all_tilt_series(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _make_project(tmp_path)

    _run_import(prefix='day1')

    global_df = starfile.read('Import/tilt_series.star')
    assert list(global_df['rlnTomoName']) == ['day1_TS_01', 'day1_TS_02']
    assert _movie_names('Import/tilt_series/day1_TS_02.star') == [
        'TS_02_001_0.0.tif', 'TS_02_002_-3.0.tif', 'TS_02_003_3.0.tif'
    ]
