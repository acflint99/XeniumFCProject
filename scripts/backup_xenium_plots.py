#!/usr/bin/env python3
"""Check/resume plot-only backups. Python standard library; never overwrite files."""
import argparse
import csv
import datetime
import fcntl
import os
from pathlib import Path
import shutil
import time
import uuid

EXTENSIONS = {'.pdf', '.png', '.jpg', '.jpeg', '.tif', '.tiff', '.svg'}


def gb(size):
    return '{:.2f} GiB'.format(size / 1024 ** 3)


def state(source, target):
    if target.is_symlink():
        return 'conflict'
    if not target.exists():
        return 'missing'
    if not target.is_file():
        return 'conflict'
    a, b = source.stat(), target.stat()
    # Quick metadata comparison, not a content checksum. cp -p preserves mtime.
    if a.st_size == b.st_size and abs(a.st_mtime_ns - b.st_mtime_ns) < 1000000000:
        return 'matched'
    return 'conflict'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', default='outputs/xenium')
    parser.add_argument('--backup-dir', help='Existing backup root containing outputs/xenium/...')
    parser.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    root = Path.cwd().resolve()
    source = Path(args.source).resolve()
    source.relative_to(root)  # Keep the established project-relative layout.
    if not source.is_dir():
        parser.error('Missing source directory: {}'.format(source))
    files = sorted(p for p in source.rglob('*')
                   if p.is_file() and not p.is_symlink() and p.suffix.lower() in EXTENSIONS)
    if not files:
        parser.error('No plot files found; no backup created.')
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    if args.backup_dir:
        backup = Path(args.backup_dir).resolve()
    else:
        candidates = [p for p in (root / 'plot_backups').glob('before_fixed_qc.*')
                      if p.is_dir() and not p.is_symlink()]
        if candidates:
            backup = max(candidates, key=lambda p: p.stat().st_mtime_ns)
            print('Automatically selected latest before_fixed_qc.* backup; use --backup-dir to choose another.', flush=True)
        elif args.check_only:
            parser.error('No prior before_fixed_qc.* backup found. Set --backup-dir explicitly, or run copy mode to create one.')
        else:
            backup = root / 'plot_backups' / ('before_fixed_qc.' + stamp + '.' + uuid.uuid4().hex[:8])
    if backup == root or backup == source or source in backup.parents:
        parser.error('Backup must be outside the source plot tree and must not be the project root.')
    print('Source: {}'.format(source), flush=True)
    print('Backup: {}'.format(backup), flush=True)
    entries = [(p, backup / p.relative_to(root)) for p in files]
    states = [state(p, dest) for p, dest in entries]
    sizes = [p.stat().st_size for p in files]
    total = sum(sizes)
    matched = sum(s == 'matched' for s in states)
    matched_bytes = sum(size for size, s in zip(sizes, states) if s == 'matched')
    print('CHECK: total={} files / {}; matched={} files / {}; missing={}; conflicts={}; {:.1f}% of bytes already matched'.format(
        len(files), gb(total), matched, gb(matched_bytes), states.count('missing'),
        states.count('conflict'), 100 * matched_bytes / total if total else 100), flush=True)
    print('Matched means same size and modification time within one second; no checksum comparison.', flush=True)
    for (p, _), status in zip(entries, states):
        if status == 'conflict':
            print('CONFLICT (will not overwrite): {}'.format(p.relative_to(root)), flush=True)
    if args.check_only:
        return 0
    backup.mkdir(parents=True, exist_ok=True)
    with (backup / '.plot_backup.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError('Another instance is copying to this backup. Use --check-only for progress.')
        report = backup / ('copy_status_' + stamp + '_' + uuid.uuid4().hex[:8] + '.csv')
        copied, copied_bytes, last = 0, 0, time.monotonic()
        started = last
        with report.open('x', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['source', 'destination', 'source_bytes', 'status'])
            for (p, dest), status, size in zip(entries, states, sizes):
                if status == 'missing':
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    partial = dest.parent / ('.' + dest.name + '.partial.' + uuid.uuid4().hex[:8])
                    before = p.stat()
                    file_bytes = 0
                    with p.open('rb') as src, partial.open('xb') as dst:
                        while True:
                            chunk = src.read(8 * 1024 * 1024)
                            if not chunk:
                                break
                            dst.write(chunk)
                            file_bytes += len(chunk)
                            if time.monotonic() - last >= 30:
                                print('COPYING: {} / {} files complete; {} verified or copied; current={} ({}/{})'.format(
                                    matched + copied, len(files), gb(matched_bytes + copied_bytes),
                                    p.relative_to(root), gb(file_bytes), gb(size)), flush=True)
                                last = time.monotonic()
                    after = p.stat()
                    if before.st_size != after.st_size or before.st_mtime_ns != after.st_mtime_ns:
                        raise RuntimeError('Source changed during copying; partial retained at {}'.format(partial))
                    shutil.copystat(str(p), str(partial))
                    # Publish atomically without replacing an existing destination.
                    # The temporary file is a real copy, not a hard link to source data.
                    os.link(str(partial), str(dest))
                    partial.unlink()
                    if state(p, dest) != 'matched':
                        raise RuntimeError('Post-copy metadata verification failed: {}'.format(dest))
                    copied += 1
                    copied_bytes += size
                    status = 'copied'
                writer.writerow([str(p.relative_to(root)), str(dest), size, status])
                handle.flush()
                if time.monotonic() - last >= 30:
                    print('PROGRESS: {}/{} files matched or copied; {}'.format(
                        matched + copied, len(files), gb(matched_bytes + copied_bytes)), flush=True)
                    last = time.monotonic()
        # Recheck current files: catches new/changed plots during the backup.
        final_files = sorted(p for p in source.rglob('*')
                             if p.is_file() and not p.is_symlink() and p.suffix.lower() in EXTENSIONS)
        if final_files != files:
            raise RuntimeError('Source plot set changed. No completion marker written; rerun check-only.')
        unresolved = [p for p, dest in entries if state(p, dest) != 'matched']
        print('FINISHED: previously matched={}; newly copied={}; unresolved={}; elapsed={:.1f} min; report={}'.format(
            matched, copied, len(unresolved), (time.monotonic() - started) / 60, report), flush=True)
        if unresolved:
            print('Existing differing files were preserved. Review conflicts before starting QC.', flush=True)
            return 2
        marker = backup / ('BACKUP_COMPLETE_' + stamp + '_' + uuid.uuid4().hex[:8] + '.txt')
        marker.write_text('All {} current plot files matched by size/mtime.\nSource: {}\n'.format(len(files), source))
        print('BACKUP COMPLETE: {}'.format(backup), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
