#!/usr/bin/env python3
"""
animate_particles.py — рендер анимации движения частиц по всем VTU-файлам.

Использование:
    python3 animate_particles.py [--skip N] [--fps FPS] [--out FILE]

По умолчанию: каждый 10-й кадр, 15 fps, сохраняется в particles.mp4.
"""
import os
import sys
import glob
import argparse
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter
from xml.etree import ElementTree as ET


def parse_vtu(filepath):
    """Читает координаты частиц из VTU-файла."""
    tree = ET.parse(filepath)
    root = tree.getroot()
    data_array = root.find('.//Points/DataArray')
    if data_array is None or not data_array.text:
        return np.zeros((0, 3))
    coords = np.fromstring(data_array.text, sep=' ', dtype=np.float64)
    return coords.reshape(-1, 3)


def extract_time(filename):
    """particles_0.001.vtu -> 0.001"""
    base = os.path.basename(filename)
    import re
    m = re.match(r'particles_([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\.vtu$', base)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            return None
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--skip', type=int, default=2,
                        help='Рендерить каждый N-й кадр (по умолчанию 10)')
    parser.add_argument('--fps', type=int, default=15,
                        help='FPS анимации (по умолчанию 15)')
    parser.add_argument('--out', type=str, default='particles.mp4',
                        help='Имя выходного файла (mp4 или gif)')
    parser.add_argument('--point-size', type=float, default=3.0,
                        help='Размер точек')
    args = parser.parse_args()

    # Собираем все VTU и сортируем по времени
    vtu_files = sorted(glob.glob('particles_*.vtu'), key=lambda f: extract_time(f) or 0.0)
    vtu_files = [f for f in vtu_files if extract_time(f) is not None]
    
    if not vtu_files:
        print("❌ VTU файлы не найдены!")
        return

    # Прореживаем кадры
    vtu_files = vtu_files[::args.skip]
    times = [extract_time(f) for f in vtu_files]
    print(f"📂 Всего VTU: {len(glob.glob('particles_*.vtu'))}, "
          f"рендерим каждый {args.skip}-й → {len(vtu_files)} кадров")
    print(f"🎬 Выход: {args.out} @ {args.fps} fps")

    # Фиксированные границы (геометрия канала из blockMeshDict)
    XMIN, XMAX = -0.02, 0.62
    YMIN, YMAX = -0.02, 0.12

    # Контур геометрии (уступ)
    contour_x = [0, 0, 0.6, 0.6, 0.1, 0.1, 0, 0]
    contour_y = [0.05, 0.1, 0.1, 0.0, 0.0, 0.05, 0.05, 0.1]

    # Создаём фигуру
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.set_xlim(XMIN, XMAX)
    ax.set_ylim(YMIN, YMAX)
    ax.set_aspect('equal')
    ax.set_xlabel('X [m]', fontsize=12)
    ax.set_ylabel('Y [m]', fontsize=12)
    ax.plot(contour_x, contour_y, color='red', linewidth=2.5, 
            label='Geometry', zorder=10)
    ax.grid(True, linestyle='--', alpha=0.3)
    
    title = ax.set_title('', fontsize=13, fontweight='bold')
    
    # Scatter для частиц (создаём пустой, будем обновлять)
    sc = ax.scatter([], [], s=args.point_size, c='dodgerblue', 
                    alpha=0.7, edgecolors='none', zorder=5)
    
    # Счётчик частиц
    count_text = ax.text(0.02, 0.97, '', transform=ax.transAxes,
                         fontsize=11, verticalalignment='top',
                         bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    def init():
        sc.set_offsets(np.empty((0, 2)))
        count_text.set_text('')
        return sc, count_text, title

    def update(frame_idx):
        filepath = vtu_files[frame_idx]
        t = times[frame_idx]
        
        coords = parse_vtu(filepath)
        if coords.size == 0:
            return sc, count_text, title
        
        x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
        
        # Фильтруем мёртвые частицы (1e10)
        mask = (x < 1e5) & (y < 1e5) & (x > -1e5)
        x, y = x[mask], y[mask]
        
        sc.set_offsets(np.column_stack([x, y]))
        count_text.set_text(f'Active: {len(x)}')
        title.set_text(f'Particles at t = {t:.4f} s  (frame {frame_idx+1}/{len(vtu_files)})')
        
        # Прогресс
        if frame_idx % 5 == 0:
            print(f"  🎞  [{frame_idx+1:3d}/{len(vtu_files)}] t={t:.4f}s, "
                  f"particles={len(x)}")
        
        return sc, count_text, title

    # Рендерим
    print("🎨 Начинаю рендер...")
    anim = FuncAnimation(fig, update, frames=len(vtu_files),
                         init_func=init, blit=False, interval=1000/args.fps)

    # Сохраняем (MP4 если есть ffmpeg, иначе GIF)
    if args.out.endswith('.gif'):
        writer = PillowWriter(fps=args.fps)
    else:
        try:
            writer = FFMpegWriter(fps=args.fps, bitrate=2000)
        except Exception:
            print("⚠️  ffmpeg не найден, сохраняю в GIF")
            args.out = args.out.replace('.mp4', '.gif')
            writer = PillowWriter(fps=args.fps)

    anim.save(args.out, writer=writer)
    print(f"\n✅ Готово! Сохранено: {args.out}")
    print(f"   Размер: {os.path.getsize(args.out)/1024/1024:.1f} MB")


if __name__ == "__main__":
    main()