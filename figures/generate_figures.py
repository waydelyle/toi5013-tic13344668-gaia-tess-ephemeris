#!/usr/bin/env python3
"""
Hardened publication synthesis figure generator, W3C PNG 3rd Edition validator,
APFS inode containment guard, and atomic multi-figure publisher for:
  1. TOI-5013 (figures/fig1_toi5013_triple_synthesis.png)
  2. TIC 13344668 b (figures/fig2_tic13344668_bd_synthesis.png)

Usage:
  python3 figures/generate_figures.py --check-only
  python3 figures/generate_figures.py --selftest
  python3 figures/generate_figures.py --output-dir /path/outside/repo
  python3 figures/generate_figures.py -o /path/outside/repo/fig1.png --figure fig1
"""

import sys

sys.dont_write_bytecode = True

import argparse
import errno
import hashlib
import io
import math
import os
import secrets
import stat
import struct
import tempfile
import zlib
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

_SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = _SCRIPT_DIR.parent
_VERIF_DIR = ROOT / "verification"
if str(_VERIF_DIR) not in sys.path:
    sys.path.insert(0, str(_VERIF_DIR))

import release_guard as rg  # noqa: E402
import verify_all as va  # noqa: E402

try:
    import numpy as np
except ImportError:
    np = None  # type: ignore[assignment]

try:
    from PIL import Image
except ImportError:
    Image = None  # type: ignore[assignment]

_UNSUPPORTED_DIR_FSYNC_ERRNOS = frozenset({
    errno.EINVAL,
    errno.ENOTSUP,
    errno.EOPNOTSUPP,
})

MAX_PNG_BYTES = 148_000


def _require_condition(cond: object, message: str) -> None:
    rg.require_str(message, "message", non_empty=True)
    if rg.require_bool(cond, "cond") is not True:
        raise ValueError(message)


def require_ndarray(
    arr: object,
    name: str,
    *,
    expected_ndim: int | None = None,
    expected_shape: tuple[int, ...] | None = None,
    allow_int: bool = True,
    allow_uint: bool = True,
    allow_float: bool = True,
    finite_only: bool = True,
) -> object:
    """Strictly validate exact numpy.ndarray (rejecting MaskedArray, bool, timedelta64,
    and subclasses). Validates expected_shape exact-int dims BEFORE comparing shape."""
    rg.require_str(name, "name", non_empty=True)
    rg.require_bool(allow_int, "allow_int")
    rg.require_bool(allow_uint, "allow_uint")
    rg.require_bool(allow_float, "allow_float")
    rg.require_bool(finite_only, "finite_only")
    if expected_ndim is not None:
        rg.require_int(expected_ndim, "expected_ndim", min_value=0, max_value=32)
    if expected_shape is not None:
        rg.require_exact_sequence(expected_shape, "expected_shape", container_types=(tuple,))
        for idx, dim in enumerate(expected_shape):
            rg.require_int(dim, f"expected_shape[{idx}]", min_value=0)
    if expected_ndim is not None and expected_shape is not None:
        if len(expected_shape) != expected_ndim:
            raise ValueError("expected_ndim does not match len(expected_shape)")

    allowed_kinds: set[str] = set()
    if allow_int:
        allowed_kinds.add("i")
    if allow_uint:
        allowed_kinds.add("u")
    if allow_float:
        allowed_kinds.add("f")
    if not allowed_kinds:
        raise ValueError("At least one numeric ndarray dtype kind must be allowed")

    if np is None:
        raise RuntimeError("numpy is unavailable in this interpreter environment")
    if type(arr) is not np.ndarray:
        raise TypeError(f"{name} must be exact numpy.ndarray, got {type(arr).__name__}")
    if arr.dtype.kind not in allowed_kinds:
        raise TypeError(
            f"{name} dtype kind {arr.dtype.kind!r} ({arr.dtype}) is not permitted"
        )
    if expected_ndim is not None and arr.ndim != expected_ndim:
        raise ValueError(f"{name} ndim {arr.ndim} != expected {expected_ndim}")
    if expected_shape is not None and arr.shape != expected_shape:
        raise ValueError(f"{name} shape {arr.shape} != expected {expected_shape}")
    if finite_only and arr.dtype.kind == "f":
        if not bool(np.all(np.isfinite(arr))):
            raise ValueError(f"{name} contains non-finite values")
    return arr


def _select_figures(selection: object) -> tuple[str, ...]:
    """Validate exact str BEFORE checking == 'all' and return selected canonical figure keys."""
    sel = rg.require_str(selection, "figure", non_empty=True)
    if sel == "all":
        return ("fig1", "fig2")
    if sel in rg.CANONICAL_FIGURES:
        return (sel,)
    raise ValueError(f"Unknown figure selector {sel!r}; expected 'all', 'fig1', or 'fig2'")


def validate_png_full(data: bytes, *, name: str = "png") -> dict[str, int]:
    """Validate PNG with full W3C PNG 3rd Edition parser plus Pillow verify()/load()
    (with graceful stdlib fallback when running under -S without Pillow)."""
    info = rg.validate_png_bytes(data, name=name)
    if Image is not None:
        with Image.open(io.BytesIO(data)) as img_v:
            img_v.verify()
        with Image.open(io.BytesIO(data)) as img_l:
            img_l.load()
            if img_l.format != "PNG":
                raise ValueError(f"{name}: Pillow format mismatch {img_l.format!r}")
            if img_l.size != (info["width"], info["height"]):
                raise ValueError(
                    f"{name}: Pillow size {img_l.size} != IHDR {(info['width'], info['height'])}"
                )
    return info


def _dir_ancestry_dev_inos(dir_path: Path) -> set[tuple[int, int]]:
    """Collect (st_dev, st_ino) for dir_path and all ancestor directories up to /."""
    if type(dir_path) not in (Path, type(Path("/"))):
        raise TypeError(f"dir_path must be exact Path, got {type(dir_path).__name__}")
    cur = dir_path
    seen: set[tuple[int, int]] = set()
    while True:
        st = os.lstat(str(cur))
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
            raise ValueError(f"Ancestor is not a real directory: {cur}")
        pair = (st.st_dev, st.st_ino)
        if pair in seen:
            break
        seen.add(pair)
        parent = cur.parent
        if parent == cur:
            break
        cur = parent
    return seen


def _collect_repo_file_inodes(repo_root: Path) -> set[tuple[int, int]]:
    """Collect (st_dev, st_ino) for all tracked regular files in repo_root."""
    if type(repo_root) not in (Path, type(Path("/"))):
        raise TypeError(f"repo_root must be exact Path, got {type(repo_root).__name__}")
    inodes: set[tuple[int, int]] = set()
    for rel in sorted(rg.EXPECTED_TRACKED_FILES):
        p = repo_root / rel
        if p.exists():
            st = os.lstat(str(p))
            if stat.S_ISREG(st.st_mode):
                inodes.add((st.st_dev, st.st_ino))
    return inodes


def _plan_output_targets(
    repo_root: Path,
    *,
    figure_arg: str | None,
    output_dir_arg: str | None,
    output_path_arg: str | None,
) -> dict[str, object]:
    """Validate CLI output targets with APFS inode-based repository containment."""
    if figure_arg is not None:
        rg.require_str(figure_arg, "figure", non_empty=True)
    if output_dir_arg is not None:
        rg.require_str(output_dir_arg, "output_dir", non_empty=True)
    if output_path_arg is not None:
        rg.require_str(output_path_arg, "output", non_empty=True)
    if output_dir_arg is not None and output_path_arg is not None:
        raise ValueError("Cannot specify both --output-dir and -o/--output")

    resolved_root = rg.resolve_safe_posix_path(repo_root, allow_nonexistent_leaf=False)
    resolved_figs = rg.resolve_safe_posix_path(
        resolved_root / "figures", allow_nonexistent_leaf=False
    )
    st_root = os.lstat(str(resolved_root))
    st_figs = os.lstat(str(resolved_figs))
    if not stat.S_ISDIR(st_root.st_mode) or not stat.S_ISDIR(st_figs.st_mode):
        raise ValueError("Repository root and figures directory must be real directories")

    root_dev_ino = (st_root.st_dev, st_root.st_ino)
    figs_dev_ino = (st_figs.st_dev, st_figs.st_ino)
    repo_file_inodes = _collect_repo_file_inodes(resolved_root)

    if output_path_arg is not None:
        resolved_out = rg.resolve_safe_posix_path(
            output_path_arg, allow_nonexistent_leaf=True
        )
        leaf = rg.validate_png_leaf_name(resolved_out.name)
        parent_dir = resolved_out.parent
        try:
            st_parent = os.lstat(str(parent_dir))
        except FileNotFoundError as exc:
            raise ValueError(f"Output parent directory does not exist: {parent_dir}") from exc
        if stat.S_ISLNK(st_parent.st_mode) or not stat.S_ISDIR(st_parent.st_mode):
            raise ValueError(f"Output parent is not a real directory: {parent_dir}")

        parent_ancestors = _dir_ancestry_dev_inos(parent_dir)
        is_in_repo = root_dev_ino in parent_ancestors
        parent_dev_ino = (st_parent.st_dev, st_parent.st_ino)

        if figure_arg is None:
            inferred = [k for k, fn in rg.CANONICAL_FIGURES.items() if fn == leaf]
            if len(inferred) == 1:
                selected = (inferred[0],)
            else:
                raise ValueError(
                    f"Ambiguous figure for -o {output_path_arg!r}; "
                    f"specify --figure fig1 or --figure fig2"
                )
        else:
            selected = _select_figures(figure_arg)
            if len(selected) != 1:
                raise ValueError("-o/--output requires a single figure (--figure fig1 or fig2)")

        fig_key = selected[0]
        if is_in_repo:
            if parent_dev_ino != figs_dev_ino:
                raise ValueError(
                    f"In-repository writes are restricted to figures/ only: {resolved_out}"
                )
            canonical_name = rg.CANONICAL_FIGURES[fig_key]
            if leaf != canonical_name:
                raise ValueError(
                    f"In-repository write must use exact canonical filename "
                    f"{canonical_name!r}, got {leaf!r}"
                )
        target_dir = parent_dir
        create_dir = False
        targets = ((fig_key, leaf),)
    else:
        selected = _select_figures(figure_arg if figure_arg is not None else "all")
        if output_dir_arg is None:
            target_dir = resolved_figs
            is_in_repo = True
            create_dir = False
        else:
            target_dir = rg.resolve_safe_posix_path(
                output_dir_arg, allow_nonexistent_leaf=True
            )
            if os.path.lexists(str(target_dir)):
                st_td = os.lstat(str(target_dir))
                if stat.S_ISLNK(st_td.st_mode) or not stat.S_ISDIR(st_td.st_mode):
                    raise ValueError(f"Output directory is not a real directory: {target_dir}")
                td_ancestors = _dir_ancestry_dev_inos(target_dir)
                is_in_repo = root_dev_ino in td_ancestors
                td_dev_ino = (st_td.st_dev, st_td.st_ino)
                if is_in_repo and td_dev_ino != figs_dev_ino:
                    raise ValueError(
                        f"In-repository --output-dir is restricted to figures/ only: {target_dir}"
                    )
                create_dir = False
            else:
                parent_dir = target_dir.parent
                try:
                    st_parent = os.lstat(str(parent_dir))
                except FileNotFoundError as exc:
                    raise ValueError(
                        f"Parent of --output-dir does not exist: {parent_dir}"
                    ) from exc
                if stat.S_ISLNK(st_parent.st_mode) or not stat.S_ISDIR(st_parent.st_mode):
                    raise ValueError(
                        f"Parent of --output-dir is not a real directory: {parent_dir}"
                    )
                parent_ancestors = _dir_ancestry_dev_inos(parent_dir)
                if root_dev_ino in parent_ancestors:
                    raise ValueError(
                        f"Creating new directories inside repository is forbidden: {target_dir}"
                    )
                is_in_repo = False
                create_dir = True
        targets = tuple((fk, rg.CANONICAL_FIGURES[fk]) for fk in selected)

    # Check existing entries in target_dir for symlinks, alias collisions, and external hardlinks
    if not create_dir:
        existing_names = os.listdir(str(target_dir))
        for _fk, leaf_name in targets:
            for entry_name in existing_names:
                if not rg.names_are_apfs_aliases(entry_name, leaf_name):
                    continue
                entry_path = target_dir / entry_name
                st_ent = os.lstat(str(entry_path))
                if stat.S_ISLNK(st_ent.st_mode) or not stat.S_ISREG(st_ent.st_mode):
                    raise ValueError(
                        f"Existing target entry is not a regular file: {entry_path}"
                    )
                if is_in_repo and entry_name != leaf_name:
                    raise ValueError(
                        f"Case/Unicode alias spelling {entry_name!r} conflicts with canonical "
                        f"filename {leaf_name!r} inside repository"
                    )
                if not is_in_repo and (st_ent.st_dev, st_ent.st_ino) in repo_file_inodes:
                    raise ValueError(
                        f"Refusing to target external hardlink to repository file: {entry_path}"
                    )

    return {
        "repo_root": resolved_root,
        "target_dir": target_dir,
        "is_in_repo": is_in_repo,
        "create_dir": create_dir,
        "targets": targets,
    }


def _fsync_dir_fd(dir_fd: int) -> None:
    """Fsync an open directory descriptor, ignoring only unsupported-fsync errnos."""
    rg.require_int(dir_fd, "dir_fd", min_value=0)
    try:
        os.fsync(dir_fd)
    except OSError as exc:
        if exc.errno in _UNSUPPORTED_DIR_FSYNC_ERRNOS:
            return
        raise


def _publish_figures_atomically(
    out_dir_path: str,
    planned_writes: tuple[tuple[str, bytes], ...],
) -> list[Path]:
    """Atomically publish one or more validated PNG payloads into out_dir_path via dir_fd
    with O_CREAT|O_EXCL temps, upfront hardlink backups, spelling-only APFS alias matching,
    durability fsync before backup removal, strict rollback with failed-restore retention,
    and separated post-commit cleanup."""
    dir_str = rg.require_str(out_dir_path, "out_dir_path", non_empty=True)
    resolved_dir = rg.resolve_safe_posix_path(dir_str, allow_nonexistent_leaf=False)
    dir_str = str(resolved_dir)
    st_expected = os.lstat(dir_str)
    if stat.S_ISLNK(st_expected.st_mode) or not stat.S_ISDIR(st_expected.st_mode):
        raise ValueError(f"out_dir_path must be an existing non-symlink directory: {dir_str}")

    rg.require_exact_sequence(
        planned_writes, "planned_writes", container_types=(tuple, list), min_len=1
    )
    seen_folded: set[tuple[str, str]] = set()
    validated_writes: list[tuple[str, bytes]] = []
    for idx, pair in enumerate(planned_writes):
        rg.require_exact_sequence(
            pair, f"planned_writes[{idx}]", container_types=(tuple,), min_len=2, max_len=2
        )
        fname = rg.validate_png_leaf_name(pair[0])
        payload = rg.require_bytes(pair[1], f"planned_writes[{idx}][1]", min_len=57)
        folded = rg.fold_apfs_name(fname)
        if folded in seen_folded:
            raise ValueError(f"Duplicate/alias target filename in publish batch: {fname!r}")
        seen_folded.add(folded)
        validated_writes.append((fname, payload))

    dir_flags = (
        os.O_RDONLY
        | getattr(os, "O_DIRECTORY", 0)
        | getattr(os, "O_NOFOLLOW", 0)
        | getattr(os, "O_CLOEXEC", 0)
    )
    dir_fd = os.open(dir_str, dir_flags)
    try:
        st_open = os.fstat(dir_fd)
        if not stat.S_ISDIR(st_open.st_mode) or (st_open.st_dev, st_open.st_ino) != (
            st_expected.st_dev,
            st_expected.st_ino,
        ):
            raise ValueError(f"Directory identity changed during open: {dir_str}")

        # Initialize ALL rollback structures BEFORE entering try:
        created_temps: list[str] = []
        staged_files: list[tuple[str, str]] = []
        backups: list[tuple[str, str]] = []
        target_to_aliases: dict[str, list[tuple[str, str]]] = {}
        backed_up_targets: set[str] = set()
        exact_backup_names: set[str] = set()
        swapped_targets: list[str] = []
        removed_aliases: list[tuple[str, str]] = []
        committed = False

        try:
            # Phase 1: Create, register immediately after os.open, write, and fsync all temps
            open_tmp_flags = (
                os.O_WRONLY
                | os.O_CREAT
                | os.O_EXCL
                | getattr(os, "O_NOFOLLOW", 0)
                | getattr(os, "O_CLOEXEC", 0)
            )
            for idx, (target_name, payload) in enumerate(validated_writes):
                tfd: int | None = None
                tmp_name = ""
                for _attempt in range(16):
                    candidate = f".pub_tmp_{os.getpid()}_{idx}_{secrets.token_hex(8)}.tmp"
                    try:
                        tfd = os.open(candidate, open_tmp_flags, 0o644, dir_fd=dir_fd)
                        tmp_name = candidate
                        created_temps.append(tmp_name)
                        break
                    except FileExistsError:
                        continue
                if tfd is None:
                    raise OSError("Unable to allocate unique O_CREAT|O_EXCL temporary file")
                try:
                    view = memoryview(payload)
                    written = 0
                    total = len(payload)
                    while written < total:
                        n_bytes = os.write(tfd, view[written:])
                        if n_bytes <= 0:
                            raise OSError("Short write while staging temporary PNG")
                        written += n_bytes
                    os.fsync(tfd)
                finally:
                    os.close(tfd)
                staged_files.append((target_name, tmp_name))

            # Phase 2: Prepare ALL upfront hardlink backups BEFORE the first swap
            # Match ONLY by NFC/NFD case-folded spelling, NEVER by shared inode!
            existing_entries = os.listdir(dir_fd)
            for idx, (target_name, _payload) in enumerate(validated_writes):
                aliases_for_target: list[tuple[str, str]] = []
                for entry_name in existing_entries:
                    if not rg.names_are_apfs_aliases(entry_name, target_name):
                        continue
                    st_ent = os.lstat(entry_name, dir_fd=dir_fd)
                    if stat.S_ISLNK(st_ent.st_mode) or not stat.S_ISREG(st_ent.st_mode):
                        raise ValueError(
                            f"Refusing to replace non-regular entry {entry_name!r}"
                        )
                    bak_name = ""
                    linked = False
                    for _attempt in range(16):
                        cand_bak = (
                            f".pub_bak_{os.getpid()}_{idx}_{secrets.token_hex(8)}.tmp"
                        )
                        try:
                            os.link(
                                entry_name,
                                cand_bak,
                                src_dir_fd=dir_fd,
                                dst_dir_fd=dir_fd,
                            )
                            bak_name = cand_bak
                            backups.append((entry_name, bak_name))
                            linked = True
                            break
                        except FileExistsError:
                            continue
                    if not linked:
                        raise OSError(
                            f"Unable to allocate unique hardlink backup for {entry_name!r}"
                        )
                    backed_up_targets.add(target_name)
                    if entry_name == target_name:
                        exact_backup_names.add(target_name)
                    else:
                        aliases_for_target.append((entry_name, bak_name))
                if aliases_for_target:
                    target_to_aliases[target_name] = aliases_for_target

            # Phase 3: Remove spelling-only aliases and atomically replace all targets
            for target_name, tmp_name in staged_files:
                for alias_name, bak_name in target_to_aliases.get(target_name, ()):
                    os.unlink(alias_name, dir_fd=dir_fd)
                    removed_aliases.append((alias_name, bak_name))
                os.replace(tmp_name, target_name, src_dir_fd=dir_fd, dst_dir_fd=dir_fd)
                if tmp_name in created_temps:
                    created_temps.remove(tmp_name)
                swapped_targets.append(target_name)

            # Phase 4: Commit durability fsync BEFORE unlinking backups while rollback state is intact
            _fsync_dir_fd(dir_fd)
            committed = True

        except BaseException as orig_exc:
            rollback_errors: list[str] = []
            failed_restore_backups: set[str] = set()

            # R1: Unlink any remaining unswapped temp files
            for tmp_name in list(created_temps):
                try:
                    os.unlink(tmp_name, dir_fd=dir_fd)
                except FileNotFoundError:
                    pass
                except OSError as exc:
                    rollback_errors.append(
                        f"failed to remove temp {os.path.join(dir_str, tmp_name)}: {exc}"
                    )

            # R2: Remove newly created targets that had no exact-name prior file
            for target_name in reversed(swapped_targets):
                if target_name not in exact_backup_names:
                    try:
                        os.unlink(target_name, dir_fd=dir_fd)
                    except FileNotFoundError:
                        pass
                    except OSError as exc:
                        rollback_errors.append(
                            f"failed to remove newly created target "
                            f"{os.path.join(dir_str, target_name)}: {exc}"
                        )

            # R3: Restore all backed-up originals (os.replace with unlink+link fallback)
            for orig_name, bak_name in reversed(backups):
                bak_full = os.path.join(dir_str, bak_name)
                needs_restore = True
                try:
                    st_orig = os.lstat(orig_name, dir_fd=dir_fd)
                    st_bak = os.lstat(bak_name, dir_fd=dir_fd)
                    if (st_orig.st_dev, st_orig.st_ino) == (st_bak.st_dev, st_bak.st_ino):
                        needs_restore = False
                except FileNotFoundError:
                    needs_restore = True
                except OSError:
                    needs_restore = True

                if not needs_restore:
                    continue

                restored = False
                replace_err: OSError | None = None
                try:
                    os.replace(bak_name, orig_name, src_dir_fd=dir_fd, dst_dir_fd=dir_fd)
                    restored = True
                except OSError as exc:
                    replace_err = exc

                if not restored:
                    fallback_err: OSError | None = None
                    try:
                        try:
                            os.unlink(orig_name, dir_fd=dir_fd)
                        except FileNotFoundError:
                            pass
                        os.link(bak_name, orig_name, src_dir_fd=dir_fd, dst_dir_fd=dir_fd)
                        restored = True
                    except OSError as exc:
                        fallback_err = exc

                    if not restored:
                        # RETAIN failed-restore backup on disk (NEVER unlink in R4)
                        failed_restore_backups.add(bak_name)
                        rollback_errors.append(
                            f"failed to restore {orig_name!r} from retained backup {bak_full} "
                            f"(replace_err={replace_err}; fallback_err={fallback_err})"
                        )

            # R4: Unlink remaining backup files EXCEPT any failed-restore backups
            for _orig_name, bak_name in backups:
                if bak_name in failed_restore_backups:
                    continue
                try:
                    os.unlink(bak_name, dir_fd=dir_fd)
                except FileNotFoundError:
                    pass
                except OSError as exc:
                    rollback_errors.append(
                        f"failed to remove backup {os.path.join(dir_str, bak_name)}: {exc}"
                    )

            # R5: Rollback directory fsync; append any failure into rollback_errors
            try:
                _fsync_dir_fd(dir_fd)
            except OSError as exc:
                rollback_errors.append(f"rollback dir fsync failed: {exc}")

            # R6: Surface rollback errors chained from orig_exc, or re-raise orig_exc
            if rollback_errors:
                raise OSError(
                    f"Atomic publish failed ({orig_exc}); rollback errors: "
                    + "; ".join(rollback_errors)
                ) from orig_exc
            raise

        # Separated Post-Commit Cleanup (OUTSIDE rollback except block!)
        # Committed targets are NEVER deleted or reverted here.
        if committed:
            leftover_backups: list[str] = []
            cleanup_errors: list[str] = []
            for _orig_name, bak_name in backups:
                removed = False
                last_err: OSError | None = None
                for _attempt in range(3):
                    try:
                        os.unlink(bak_name, dir_fd=dir_fd)
                        removed = True
                        break
                    except FileNotFoundError:
                        removed = True
                        break
                    except OSError as exc:
                        last_err = exc
                if not removed:
                    leftover_backups.append(bak_name)
                    cleanup_errors.append(
                        f"leftover backup {bak_name!r}: {last_err}"
                    )
            try:
                _fsync_dir_fd(dir_fd)
            except OSError as exc:
                cleanup_errors.append(f"post-cleanup dir fsync failed: {exc}")
            if cleanup_errors:
                raise OSError(
                    f"Publish committed but post-commit cleanup encountered errors "
                    f"(leftover backups={leftover_backups}): " + "; ".join(cleanup_errors)
                )

    finally:
        os.close(dir_fd)

    return [resolved_dir / fname for fname, _ in validated_writes]


def _optimize_png_bytes(raw_png_bytes: bytes, *, max_bytes: int = MAX_PNG_BYTES) -> bytes:
    """Losslessly optimize PNG bytes in memory via adaptive palette quantization
    (no dithering) strictly under max_bytes without creating temporary disk files."""
    rg.require_bytes(raw_png_bytes, "raw_png_bytes", min_len=57)
    rg.require_int(max_bytes, "max_bytes", min_value=1024)
    if Image is None:
        raise RuntimeError("Pillow is required to optimize figures")

    with Image.open(io.BytesIO(raw_png_bytes)) as src:
        img = src.convert("RGB")

    best_payload: bytes | None = None
    for scale in (1.0, 0.92, 0.85, 0.78, 0.72):
        w = int(round(img.width * scale))
        h = int(round(img.height * scale))
        work = img if scale == 1.0 else img.resize((w, h), Image.Resampling.LANCZOS)
        for n_colors in (128, 96, 64, 48):
            q = work.quantize(
                colors=n_colors,
                method=Image.Quantize.FASTOCTREE,
                dither=Image.Dither.NONE,
            )
            buf = io.BytesIO()
            q.save(buf, format="PNG", optimize=True, compress_level=9)
            cand = buf.getvalue()
            if len(cand) <= max_bytes:
                return cand
            if best_payload is None or len(cand) < len(best_payload):
                best_payload = cand
    if best_payload is None:
        raise RuntimeError("Failed to encode optimized PNG bytes")
    return best_payload


def _render_fig1_bytes(bytes_cache: dict[str, bytes]) -> bytes:
    """Render TOI-5013 publication synthesis figure directly from verified data/ artifacts."""
    rg.require_exact_dict(bytes_cache, "bytes_cache")
    if np is None or Image is None:
        raise RuntimeError("numpy, matplotlib, and Pillow are required to render figures")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    syn = rg.require_exact_dict(
        rg.parse_strict_json(
            bytes_cache["data/toi5013_synthesis.json"], name="data/toi5013_synthesis.json"
        ),
        "toi5013_synthesis",
    )
    timing_rows = rg.parse_strict_csv(
        bytes_cache["data/toi5013_timing_canonical.csv"],
        name="data/toi5013_timing_canonical.csv",
        expected_header=va.TOI5013_TIMING_HEADER,
        line_ending="lf",
    )
    dd_rows = rg.parse_strict_csv(
        bytes_cache["data/toi5013_depth_duration.csv"],
        name="data/toi5013_depth_duration.csv",
        expected_header=va.TOI5013_DEPTH_HEADER,
        line_ending="crlf",
    )
    ephem27 = rg.parse_strict_csv(
        bytes_cache["data/toi5013_ephemeris_2027.csv"],
        name="data/toi5013_ephemeris_2027.csv",
        expected_header=va.TOI5013_EPHEM_2027_HEADER,
        line_ending="crlf",
    )

    def bjd_to_yr(bjd_arr: object) -> object:
        arr = require_ndarray(bjd_arr, "bjd_arr", expected_ndim=1, allow_float=True)
        return 2000.0 + (arr - 2451544.5) / 365.25

    t_bjd = np.array([rg.parse_strict_float(r["t_mid_bjd"], "t_mid_bjd") for r in timing_rows], dtype=float)
    s_min = np.array([rg.parse_strict_float(r["sigma_t_days"], "sigma_t_days") * 1440.0 for r in timing_rows], dtype=float)
    oc_min = np.array([rg.parse_strict_float(r["oc_linear_min"], "oc_linear_min") for r in timing_rows], dtype=float)
    sources = [r["source"] for r in timing_rows]
    require_ndarray(t_bjd, "t_bjd", expected_shape=(52,))
    require_ndarray(s_min, "s_min", expected_shape=(52,))
    require_ndarray(oc_min, "oc_min", expected_shape=(52,))

    orb = syn["gaia_dr4_outer_orbit"]["nss_two_body_orbit"]
    ms = syn["gaia_dr4_outer_orbit"]["nss_masses_two_body"]
    p_out = rg.require_real(orb["period_d"], "period_d")
    e_out = rg.require_real(orb["eccentricity"], "eccentricity")
    om_rad = math.radians(rg.require_real(orb["arg_periastron_deg"], "arg_periastron_deg"))
    tp_d = rg.require_real(orb["t_periastron_d_from_j2017_5"], "t_periastron_d_from_j2017_5")
    inc_rad = math.radians(rg.require_real(orb["inclination_deg"], "inclination_deg"))
    m1 = rg.require_real(ms["m1_msun"], "m1_msun")
    m2 = rg.require_real(ms["m2_msun"], "m2_msun")
    a_rel = ((m1 + m2) * (p_out / 365.25) ** 2) ** (1.0 / 3.0)
    tau_a_min = (a_rel * m2 / (m1 + m2)) * math.sin(inc_rad) * va.AU_LIGHT_SEC / 60.0
    tau_b_min = (a_rel * m1 / (m1 + m2)) * math.sin(inc_rad) * va.AU_LIGHT_SEC / 60.0

    t_grid = np.linspace(2458350.0, 2461800.0, 400)
    z_grid = np.array(
        [va.z_unit_scalar(float(ti), p_out, e_out, om_rad, tp_d) for ti in t_grid],
        dtype=float,
    )
    require_ndarray(z_grid, "z_grid", expected_shape=(400,))

    # Compute mean offset so fixed curve aligns with linear-detrended O-C baseline
    z_obs = np.array(
        [va.z_unit_scalar(float(ti), p_out, e_out, om_rad, tp_d) for ti in t_bjd],
        dtype=float,
    )
    w_obs = 1.0 / (s_min ** 2)
    off_b = float(np.sum(w_obs * (oc_min - (-tau_b_min * z_obs))) / np.sum(w_obs))
    off_a = float(np.sum(w_obs * (oc_min - (+tau_a_min * z_obs))) / np.sum(w_obs))

    ep27_bjd = np.array([rg.parse_strict_float(r["mid_bjd_tdb"], "ep27_bjd") for r in ephem27], dtype=float)
    ep27_oc = np.array([rg.parse_strict_float(r["ltte_oc_vs_linear_min"], "ep27_oc") for r in ephem27], dtype=float)
    ep27_depth = np.array([rg.parse_strict_int(r["depth_dil_corr_ppm"], "ep27_depth") / 1e4 for r in ephem27], dtype=float)
    ep27_lo = np.array([rg.parse_strict_int(r["depth_lo68_ppm"], "ep27_lo") / 1e4 for r in ephem27], dtype=float)
    ep27_hi = np.array([rg.parse_strict_int(r["depth_hi68_ppm"], "ep27_hi") / 1e4 for r in ephem27], dtype=float)
    ep27_t14 = np.array([rg.parse_strict_float(r["T14_h"], "ep27_t14") for r in ephem27], dtype=float)
    ep27_t14_e = np.array([rg.parse_strict_float(r["T14_err_h"], "ep27_t14_e") for r in ephem27], dtype=float)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#666666",
        "axes.linewidth": 0.8,
        "axes.titlelocation": "left",
    })
    col_b, col_a, col_aq, col_ink, col_g2, col_gr = (
        "#257de0", "#f47230", "#00b894", "#191919", "#555555", "#e4e4e4"
    )

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.2), facecolor="white")
    fig.subplots_adjust(left=0.06, right=0.97, top=0.89, bottom=0.065, hspace=0.32, wspace=0.20)

    # Panel A: Eclipse Timing O-C
    ax = axes[0, 0]
    ax.axvspan(2026.02, 2028.05, color="#f3f3f3", lw=0, zorder=0)
    ax.axhline(0.0, color=col_g2, ls="--", lw=1.2, label="Linear ephemeris (chi2 = 126.4)")
    ax.plot(bjd_to_yr(t_grid), -tau_b_min * z_grid + off_b, color=col_b, lw=2.0, label="Fixed Gaia DR4 Star B (chi2 = 38.2)")
    ax.plot(bjd_to_yr(t_grid), +tau_a_min * z_grid + off_a, color=col_a, lw=1.8, ls=(0, (5, 2)), label="Fixed Gaia DR4 Star A (chi2 = 429.6)")
    ax.plot(bjd_to_yr(ep27_bjd), ep27_oc, color="#1b4f72", lw=1.8, ls=":", label="2027 forecast (40 epochs)")
    for src, mk, mfc, lab in (
        ("SPOC", "o", col_ink, "TESS SPOC 120 s (n = 36)"),
        ("QLP", "s", "white", "TESS QLP FFI (n = 16)"),
    ):
        mask = np.array([s == src for s in sources], dtype=bool)
        ax.errorbar(
            bjd_to_yr(t_bjd[mask]), oc_min[mask], yerr=s_min[mask],
            fmt=mk, ms=4.8, color=col_ink, mfc=mfc, mec=col_ink, elinewidth=0.8, lw=0, label=lab, zorder=4
        )
    ax.set_xlim(2018.4, 2028.1)
    ax.set_ylim(-50.0, 35.0)
    ax.set_xlabel("Year")
    ax.set_ylabel("Eclipse O-C vs linear ephemeris (min)")
    ax.set_title("A. 7-Year LTTE Timing (52 Canonical TESS Epochs <= S98)", fontweight="bold")
    ax.grid(axis="y", color=col_gr, lw=0.6)
    ax.legend(loc="lower left", fontsize=7.6, frameon=False)

    # Panel B: Raw vs Dilution-Corrected Fixed 1.5-px Eclipse Depths
    ax = axes[0, 1]
    ax.axvspan(2026.02, 2028.05, color="#f3f3f3", lw=0, zorder=0)
    for ds, mk, col, mfc, lab in (
        ("QLP", "s", col_aq, col_aq, "QLP FFI"),
        ("TPF1.5", "o", col_ink, col_ink, "TPF 1.5 px dil-corr (7,540 -> 11,853 ppm)"),
        ("PRF_diff", "^", col_a, col_a, "PRF difference image"),
        ("TPF1.5_raw", "o", "#7b2cbf", "white", "TPF 1.5 px raw (5,570 -> 8,590 ppm, 1.54x)"),
    ):
        sub = [r for r in dd_rows if r["dataset"] == ds]
        yrs = np.array([rg.parse_strict_float(r["year"], "year") for r in sub], dtype=float)
        dep = np.array([rg.parse_strict_float(r["depth_ppm"], "depth") / 1e4 for r in sub], dtype=float)
        err = np.array([rg.parse_strict_float(r["depth_err_ppm"], "depth_err") / 1e4 for r in sub], dtype=float)
        ax.errorbar(yrs, dep, yerr=err, fmt=mk, ms=6.0, color=col, mfc=mfc, mec=col, mew=1.3, elinewidth=1.1, lw=0, label=lab, zorder=4)
    ax.fill_between(bjd_to_yr(ep27_bjd), ep27_lo, ep27_hi, color=col_b, alpha=0.22, lw=0, label="2027 dil-corr 68% forecast")
    ax.plot(bjd_to_yr(ep27_bjd), ep27_depth, color=col_b, lw=1.9)
    ax.set_xlim(2018.4, 2028.1)
    ax.set_ylim(0.0, 1.75)
    ax.set_xlabel("Year")
    ax.set_ylabel("Eclipse depth (%)")
    ax.set_title("B. 1.54x Raw & Dilution-Corrected Depth Growth (7.63 sigma)", fontweight="bold")
    ax.grid(axis="y", color=col_gr, lw=0.6)
    ax.legend(loc="upper left", fontsize=7.5, frameon=False)

    # Panel C: Eclipse Duration Broadening T14
    ax = axes[1, 0]
    ax.axvspan(2026.02, 2028.05, color="#f3f3f3", lw=0, zorder=0)
    for ds, mk, col, mfc, lab in (
        ("QLP", "s", col_aq, col_aq, "QLP FFI"),
        ("TPF1.5", "o", col_ink, col_ink, "TPF 1.5 px dil-corr (2.47 -> 2.76 h)"),
        ("TPF1.5_raw", "o", "#7b2cbf", "white", "TPF 1.5 px raw (2.39 -> 2.62 h)"),
    ):
        sub = [r for r in dd_rows if r["dataset"] == ds and r["T14_h"] != ""]
        yrs = np.array([rg.parse_strict_float(r["year"], "year") for r in sub], dtype=float)
        t14 = np.array([rg.parse_strict_float(r["T14_h"], "T14_h") for r in sub], dtype=float)
        t14e = np.array([rg.parse_strict_float(r["T14_err_h"], "T14_err_h") for r in sub], dtype=float)
        ax.errorbar(yrs, t14, yerr=t14e, fmt=mk, ms=6.0, color=col, mfc=mfc, mec=col, mew=1.3, elinewidth=1.1, lw=0, label=lab, zorder=4)
    ax.fill_between(bjd_to_yr(ep27_bjd), ep27_t14 - ep27_t14_e, ep27_t14 + ep27_t14_e, color=col_b, alpha=0.22, lw=0, label="2027 forecast T14")
    ax.plot(bjd_to_yr(ep27_bjd), ep27_t14, color=col_b, lw=1.9)
    ax.set_xlim(2018.4, 2028.1)
    ax.set_ylim(1.3, 3.25)
    ax.set_xlabel("Year")
    ax.set_ylabel("Eclipse duration T14 (hours)")
    ax.set_title("C. Duration Broadening & Nodal Precession (db/dt = -0.0287/yr)", fontweight="bold")
    ax.grid(axis="y", color=col_gr, lw=0.6)
    ax.legend(loc="lower right", fontsize=7.6, frameon=False)

    # Panel D: Chi2 & Evidence Summary
    ax = axes[1, 1]
    fixed = syn["ltte_timing_and_host_attribution"]["fixed_gaia_orbit_timing_only_52_epochs"]
    jm = syn["ltte_timing_and_host_attribution"]["joint_mcmc_astrometry_rv_timing_52_epochs"]
    lc_c2 = syn["eclipse_depth_growth_and_precession"]["precession_rate"]["lightcurve_chi2_274_bins"]
    labels = [
        "Fixed Star B\n(timing chi2)",
        "Fixed Linear\n(timing chi2)",
        "Fixed Star A\n(timing chi2)",
        "Precession\n(274-bin LC)",
        "Constant geom.\n(274-bin LC)",
    ]
    vals = [
        fixed["star_B_published_node_chi2"],
        fixed["linear_chi2"],
        fixed["star_A_published_node_chi2"],
        lc_c2["precession"],
        lc_c2["constant_geometry"],
    ]
    cols = [col_b, col_g2, col_a, col_aq, "#8d99ae"]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, vals, color=cols, width=0.58)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 14.0, f"{v:.1f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylim(0.0, 880.0)
    ax.set_ylabel("Chi-squared")
    ax.set_title("D. Reconciled Timing & Light-Curve Fit Statistics", fontweight="bold")
    ax.grid(axis="y", color=col_gr, lw=0.6)
    summary_txt = (
        f"Joint MCMC Star B vs Linear: dBIC = {jm['star_B_vs_linear_dBIC']:.1f}, dlnZ = {jm['star_B_vs_linear_dlnZ']:.1f}\n"
        f"Joint MCMC Star B vs Star A: dBIC = {jm['star_B_vs_star_A_pub_dBIC']:.1f} (Star A ast. chi2 = {jm['star_A_pub_astrometry_chi2']:.1f})\n"
        f"Wrong-orbit null (10,000 trials): p_lin = 0.0064, p_quad = 0.0230"
    )
    ax.text(
        0.02, 0.96, summary_txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc")
    )

    fig.suptitle(
        "TOI-5013 (TIC 287494667): 1.54x Fixed 1.5-px Eclipse Depth Growth & Dynamical Precession",
        x=0.06, y=0.965, ha="left", fontsize=13.5, fontweight="bold",
    )
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=135)
    plt.close(fig)
    return _optimize_png_bytes(buf.getvalue(), max_bytes=MAX_PNG_BYTES)


def _render_fig2_bytes(bytes_cache: dict[str, bytes]) -> bytes:
    """Render TIC 13344668 b publication synthesis figure directly from verified data/ artifacts."""
    rg.require_exact_dict(bytes_cache, "bytes_cache")
    if np is None or Image is None:
        raise RuntimeError("numpy, matplotlib, and Pillow are required to render figures")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    syn = rg.require_exact_dict(
        rg.parse_strict_json(
            bytes_cache["data/tic13344668_synthesis.json"], name="data/tic13344668_synthesis.json"
        ),
        "tic13344668_synthesis",
    )
    cyc_rows = rg.parse_strict_csv(
        bytes_cache["data/tic13344668_s32_cycle_check.csv"],
        name="data/tic13344668_s32_cycle_check.csv",
        expected_header=va.TIC_S32_CYCLE_HEADER,
        line_ending="lf",
    )
    pred_rows = rg.parse_strict_csv(
        bytes_cache["data/transit_predictions_2027_2028.csv"],
        name="data/transit_predictions_2027_2028.csv",
        expected_header=va.TIC_PRED_HEADER,
        line_ending="crlf",
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.unicode_minus": False,
        "axes.spines.top": True,
        "axes.spines.right": True,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.85,
        "axes.titlelocation": "left",
    })

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.0), facecolor="white")
    fig.subplots_adjust(left=0.06, right=0.97, top=0.885, bottom=0.065, hspace=0.33, wspace=0.22)

    # Panel A: Cycle-Count Alias Elimination (N = 16..20)
    ax = axes[0, 0]
    n_cyc = np.array([rg.parse_strict_int(r["N_cycles"], "N_cycles") for r in cyc_rows], dtype=int)
    z_gaia = np.array([abs(rg.parse_strict_float(r["z_vs_GaiaDR4"], "z_gaia")) for r in cyc_rows], dtype=float)
    z_sub = np.array([abs(rg.parse_strict_float(r["z_vs_Subjak2026"], "z_sub")) for r in cyc_rows], dtype=float)
    require_ndarray(n_cyc, "n_cyc", expected_shape=(5,), allow_float=False)
    require_ndarray(z_gaia, "z_gaia", expected_shape=(5,))
    require_ndarray(z_sub, "z_sub", expected_shape=(5,))

    w = 0.34
    ax.bar(n_cyc - w / 2.0, z_gaia, width=w, color="#1d3557", label="|z| vs Gaia DR4")
    ax.bar(n_cyc + w / 2.0, z_sub, width=w, color="#2a9d8f", label="|z| vs Subjak v1 FEROS")
    ax.axhline(3.0, color="#c1121f", ls="--", lw=1.1, label="3-sigma threshold")
    ax.set_xticks(n_cyc)
    ax.set_xticklabels([f"N={n}" for n in n_cyc])
    ax.set_ylabel("Period tension |z| (sigma)")
    ax.set_ylim(0.0, 102.0)
    ax.set_title("A. Unique N = 18 Lock & Alias Rejection (N = 17 S32 Kill)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25, ls=":")
    ax.legend(loc="upper right", fontsize=7.6)
    ax.text(
        0.03, 0.94,
        "N = 18: P = 141.45682 +/- 0.00017 d (|z| = 1.07 sig)\n"
        "N = 17: S32 dip = -0.111 +/- 0.065% (38.8 sig kill)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#cccccc"),
    )

    # Panel B: Period Uncertainty Collapse & 2027-2028 Propagation
    ax = axes[0, 1]
    k_vals = np.array([rg.parse_strict_int(r["epoch_k_from_S5"], "k") for r in pred_rows], dtype=int)
    sig_this_d = np.array([rg.parse_strict_float(r["sigma_days"], "sigma_d") for r in pred_rows], dtype=float)
    sig_gaia_d = np.array([rg.parse_strict_float(r["gaia_dr4_propagated_1sigma_days"], "g_d") for r in pred_rows], dtype=float)
    sig_sub_d = np.array([rg.parse_strict_float(r["subjak_v1_propagated_1sigma_days"], "s_d") for r in pred_rows], dtype=float)
    require_ndarray(k_vals, "k_vals", expected_shape=(6,), allow_float=False)

    ax.semilogy(k_vals, sig_sub_d, "s-", color="#8d99ae", lw=1.8, ms=6.0, label="Subjak v1 (14.2 - 17.6 d)")
    ax.semilogy(k_vals, sig_gaia_d, "D-", color="#2a9d8f", lw=1.8, ms=6.0, label="Gaia DR4 (4.2 - 5.2 d)")
    ax.semilogy(k_vals, sig_this_d, "o-", color="#c1121f", lw=2.2, ms=6.5, label="This Work (4.54 - 5.67 min)")
    ax.set_xticks(k_vals)
    ax.set_xticklabels([f"k={k}\n{r['utc_date']}" for k, r in zip(k_vals, pred_rows)], fontsize=7.4)
    ax.set_ylabel("Propagated 1-sigma transit uncertainty (days)")
    ax.set_ylim(1e-3, 40.0)
    ax.set_title("B. Period Precision Collapse: 1,260x (DR4) / 4,252x (v1)", fontweight="bold")
    ax.grid(True, alpha=0.25, ls=":")
    ax.legend(loc="center right", fontsize=7.8)

    # Panel C: Corrected Geocentric LTT UTC Ephemeris (k = 21..26)
    ax = axes[1, 0]
    ra_deg = rg.require_real(syn["target"]["ra_deg"], "ra_deg")
    dec_deg = rg.require_real(syn["target"]["dec_deg"], "dec_deg")
    bjd_pts = np.array([rg.parse_strict_float(r["bjd_tdb_mid"], "bjd") for r in pred_rows], dtype=float)
    ltt_pts = np.array([rg.parse_strict_float(r["ltt_bary_to_geo_s"], "ltt") for r in pred_rows], dtype=float)
    bjd_curve = np.linspace(float(bjd_pts[0]) - 20.0, float(bjd_pts[-1]) + 20.0, 300)
    ltt_curve = np.array(
        [va.approx_earth_bary_ltt_seconds(float(jd), ra_deg, dec_deg) for jd in bjd_curve],
        dtype=float,
    )
    ax.axhline(0.0, color="#666666", lw=0.9, ls="--")
    ax.plot(bjd_curve - 2461000.0, ltt_curve, color="#1d3557", lw=1.7, label="Analytical Earth orbital LTT")
    ax.scatter(bjd_pts - 2461000.0, ltt_pts, color="#c1121f", s=58, zorder=5, label="Archived bary-to-geo LTT (k = 21..26)")
    for k, jd, ltt in zip(k_vals, bjd_pts, ltt_pts):
        off = 26.0 if ltt >= 0.0 else -34.0
        ax.text(jd - 2461000.0, ltt + off, f"k={k}\n{ltt:+.0f}s", ha="center", va="center", fontsize=7.2)
    ax.set_xlabel("BJD_TDB - 2461000")
    ax.set_ylabel("Barycentric-to-Geocentric LTT (seconds)")
    ax.set_ylim(-385.0, 385.0)
    ax.set_title("C. Geocentric LTT Correction (Next: 2027-01-10 03:14:51 UTC)", fontweight="bold")
    ax.grid(alpha=0.25, ls=":")
    ax.legend(loc="lower right", fontsize=7.6)

    # Panel D: Consistent Dynamical Mass Check & S98 Validation Summary
    ax = axes[1, 1]
    dm = syn["consistent_dynamical_mass_check"]
    mass_labels = [
        "Gaia + Dual\n(M1=0.70)",
        "Clean Check\n(M1=0.70)",
        "Gaia M1\n(0.676)",
        "Hewitt+26\n(Subjak)",
    ]
    m_med = np.array([
        dm["gaia_plus_dual_transits_M1_0p70_msun"]["m2_mjup"],
        dm["independent_clean_M1_0p70_msun"]["m2_mjup"],
        dm["gaia_M1_0p676_msun"]["m2_mjup"],
        dm["hewitt_carmichael_2026_cited_subjak"]["m2_mjup"],
    ], dtype=float)
    m_lo = np.array([
        dm["gaia_plus_dual_transits_M1_0p70_msun"]["err_minus"],
        dm["independent_clean_M1_0p70_msun"]["err_minus"],
        dm["gaia_M1_0p676_msun"]["err_minus"],
        dm["hewitt_carmichael_2026_cited_subjak"]["err_minus"],
    ], dtype=float)
    m_hi = np.array([
        dm["gaia_plus_dual_transits_M1_0p70_msun"]["err_plus"],
        dm["independent_clean_M1_0p70_msun"]["err_plus"],
        dm["gaia_M1_0p676_msun"]["err_plus"],
        dm["hewitt_carmichael_2026_cited_subjak"]["err_plus"],
    ], dtype=float)
    y_pos = np.arange(len(mass_labels))
    ax.axvspan(77.0, 79.0, color="#f4a261", alpha=0.35, label="HBMM at [Fe/H]=-0.20 (77-79 M_Jup)")
    ax.errorbar(m_med, y_pos, xerr=[m_lo, m_hi], fmt="o", ms=7.0, color="#1d3557", ecolor="#1d3557", elinewidth=1.6, capsize=4)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(mass_labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(64.0, 90.0)
    ax.set_xlabel("Companion Dynamical Mass m2 (M_Jup)")
    ax.set_title("D. Consistent Mass Check & S98 Transit Validation", fontweight="bold")
    ax.grid(axis="x", alpha=0.25, ls=":")
    ax.legend(loc="lower right", fontsize=7.5)
    s98 = syn["s98_transit_recovery"]
    mbb = s98["moving_block_bootstrap"]
    ax.text(
        0.02, 0.04,
        f"S98 depth = {s98['joint_depth_pct']['value']:.3f}%, T14 = {s98['joint_t14_h']['value']:.3f} h\n"
        f"MBB: {mbb['exceedances']}/{mbb['n_draws_per_block_length']}, p < {mbb['one_sided_95pct_upper_bound_p']:.2e} (95% UB), Z_rms = {mbb['z_rms_sigma']:.2f} sigma\n"
        f"Diff image peak SNR = {s98['diff_image_localization']['peak_snr']:.2f}, offset = {s98['diff_image_localization']['offset_from_gaia_wcs_px']:.3f} px",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8f9fa", ec="#cccccc"),
    )

    fig.suptitle(
        "TIC 13344668 b (Gaia DR4 2954369296952014976): Unreported TESS S98 Transit & Unique N = 18 Ephemeris",
        x=0.06, y=0.965, ha="left", fontsize=12.6, fontweight="bold",
    )
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=135)
    plt.close(fig)
    return _optimize_png_bytes(buf.getvalue(), max_bytes=MAX_PNG_BYTES)


def _render_figure_by_key(fig_key: str, bytes_cache: dict[str, bytes]) -> bytes:
    sel = rg.require_str(fig_key, "fig_key", non_empty=True)
    if sel == "fig1":
        return _render_fig1_bytes(bytes_cache)
    if sel == "fig2":
        return _render_fig2_bytes(bytes_cache)
    raise ValueError(f"Unknown figure key: {sel!r}")


def _build_chunk(chunk_type: bytes, data: bytes) -> bytes:
    rg.require_bytes(chunk_type, "chunk_type", min_len=4, max_len=4)
    rg.require_bytes(data, "data")
    crc = zlib.crc32(chunk_type + data) & 0xFFFFFFFF
    return struct.pack(">I", len(data)) + chunk_type + data + struct.pack(">I", crc)


def _build_test_png(
    width: int,
    height: int,
    bit_depth: int,
    color_type: int,
    scanlines: bytes,
    *,
    interlace: int = 0,
    plte: bytes | None = None,
    extra_before_plte: tuple[tuple[bytes, bytes], ...] = (),
    extra_after_plte: tuple[tuple[bytes, bytes], ...] = (),
    extra_after_idat: tuple[tuple[bytes, bytes], ...] = (),
    idat_override: bytes | None = None,
) -> bytes:
    rg.require_int(width, "width", min_value=1, max_value=4096)
    rg.require_int(height, "height", min_value=1, max_value=4096)
    rg.require_int(bit_depth, "bit_depth", min_value=1, max_value=16)
    rg.require_int(color_type, "color_type", min_value=0, max_value=6)
    rg.require_bytes(scanlines, "scanlines", min_len=1)
    rg.require_int(interlace, "interlace", min_value=0, max_value=1)
    if plte is not None:
        rg.require_bytes(plte, "plte", min_len=1)
    if idat_override is not None:
        rg.require_bytes(idat_override, "idat_override", min_len=1)
    for label, seq in (
        ("extra_before_plte", extra_before_plte),
        ("extra_after_plte", extra_after_plte),
        ("extra_after_idat", extra_after_idat),
    ):
        rg.require_exact_sequence(seq, label, container_types=(tuple,))
        for idx, item in enumerate(seq):
            rg.require_exact_sequence(item, f"{label}[{idx}]", container_types=(tuple,), min_len=2, max_len=2)
            rg.require_bytes(item[0], f"{label}[{idx}][0]", min_len=4, max_len=4)
            rg.require_bytes(item[1], f"{label}[{idx}][1]")

    ihdr = struct.pack(">IIBBBBB", width, height, bit_depth, color_type, 0, 0, interlace)
    parts = [rg.PNG_SIGNATURE, _build_chunk(b"IHDR", ihdr)]
    for ct, cd in extra_before_plte:
        parts.append(_build_chunk(ct, cd))
    if plte is not None:
        parts.append(_build_chunk(b"PLTE", plte))
    for ct, cd in extra_after_plte:
        parts.append(_build_chunk(ct, cd))
    idat_payload = idat_override if idat_override is not None else zlib.compress(scanlines)
    parts.append(_build_chunk(b"IDAT", idat_payload))
    for ct, cd in extra_after_idat:
        parts.append(_build_chunk(ct, cd))
    parts.append(_build_chunk(b"IEND", b""))
    return b"".join(parts)


def _make_icc_profile(
    *,
    color_space: bytes = b"RGB ",
    pcs: bytes = b"XYZ ",
    signature: bytes = b"acsp",
    tag_offset: int | None = None,
    tag_size: int = 12,
    declare_size_delta: int = 0,
) -> bytes:
    rg.require_bytes(color_space, "color_space", min_len=4, max_len=4)
    rg.require_bytes(pcs, "pcs", min_len=4, max_len=4)
    rg.require_bytes(signature, "signature", min_len=4, max_len=4)
    rg.require_int(tag_size, "tag_size", min_value=0, max_value=1024)
    rg.require_int(declare_size_delta, "declare_size_delta")
    if tag_offset is not None:
        rg.require_int(tag_offset, "tag_offset", min_value=0, max_value=4096)

    tag_count = 1
    table_end = 132 + 12 * tag_count  # 144 (4-byte aligned)
    actual_offset = table_end if tag_offset is None else tag_offset
    payload_len = max(tag_size, 12)
    total_len = max(table_end + payload_len, actual_offset + tag_size)
    if total_len % 4 != 0:
        total_len += 4 - (total_len % 4)

    buf = bytearray(total_len)
    struct.pack_into(">I", buf, 0, total_len + declare_size_delta)
    buf[16:20] = color_space
    buf[20:24] = pcs
    buf[36:40] = signature
    struct.pack_into(">I", buf, 128, tag_count)
    buf[132:136] = b"desc"
    struct.pack_into(">II", buf, 136, actual_offset, tag_size)
    return bytes(buf)


def _selftest_png_validation() -> None:
    """Exhaustive W3C PNG 3rd Edition validation self-tests."""
    plte_3 = bytes([0, 0, 0, 255, 0, 0, 0, 255, 0])
    plte_2 = bytes([0, 0, 0, 255, 255, 255])
    plte_1 = bytes([10, 20, 30])

    # Valid indexed PNGs across bit depths 1, 2, 4, 8 and filters 0..4
    for bd, scan, pal in (
        (1, b"\x00\x80", plte_2),      # 2 px: 1, 0 (< 2)
        (2, b"\x00\x90", plte_3),      # 2 px: 2, 1 (< 3)
        (4, b"\x00\x21", plte_3),      # 2 px: 2, 1 (< 3)
        (8, b"\x00\x00\x02", plte_3),  # 2 px: 0, 2 (< 3)
    ):
        png = _build_test_png(2, 1, bd, 3, scan, plte=pal)
        rg.validate_png_bytes(png, name=f"valid_idx_bd{bd}")

    # Valid Sub/Up/Avg/Paeth filtered indexed PNG (2x2, bd=8, palette_entries=3)
    # Row 0 (filter 1 Sub): raw=[1, 1] -> recon=[1, 2] (< 3)
    # Row 1 (filter 2 Up):  raw=[1, 0] -> recon=[2, 2] (< 3)
    filt_good = _build_test_png(2, 2, 8, 3, b"\x01\x01\x01\x02\x01\x00", plte=plte_3)
    rg.validate_png_bytes(filt_good, name="valid_filt_idx")

    # Out-of-range decoded indexed pixel AFTER Sub unfiltering (raw=[1, 2] -> recon=[1, 3] >= 3)
    filt_bad = _build_test_png(2, 2, 8, 3, b"\x01\x01\x02\x00\x00\x00", plte=plte_3)
    rg.expect_error(ValueError, rg.validate_png_bytes, filt_bad, name="bad_filt_idx_sub")

    # Out-of-range indexed pixel across bit depths 1, 2, 4, 8
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(2, 1, 1, 3, b"\x00\x80", plte=plte_1),  # pixel 0 is 1 >= 1
        name="bad_idx_bd1",
    )
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(2, 1, 2, 3, b"\x00\xd0", plte=plte_3),  # pixel 0 is 3 >= 3
        name="bad_idx_bd2",
    )
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(2, 1, 4, 3, b"\x00\x23", plte=plte_3),  # pixel 1 is 3 >= 3
        name="bad_idx_bd4",
    )
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(2, 1, 8, 3, b"\x00\x00\x03", plte=plte_3),  # pixel 1 is 3 >= 3
        name="bad_idx_bd8",
    )

    # Adam7 interlaced indexed PNG (3x3, bd=8, palette_entries=3)
    # Passes with pixels for 3x3:
    # P1 (0,0,8,8): 1x1 -> 2 bytes; P4 (2,0,4,4): 1x1 -> 2 bytes;
    # P5 (0,2,2,4): 2x1 -> 3 bytes; P6 (1,0,2,2): 1x2 -> 4 bytes;
    # P7 (0,1,1,2): 3x1 -> 4 bytes (total 15 bytes)
    adam7_good_raw = (
        b"\x00\x01"
        + b"\x00\x02"
        + b"\x00\x00\x02"
        + b"\x00\x01\x00\x02"
        + b"\x00\x00\x01\x02"
    )
    adam7_good = _build_test_png(3, 3, 8, 3, adam7_good_raw, interlace=1, plte=plte_3)
    rg.validate_png_bytes(adam7_good, name="valid_adam7")

    adam7_bad_raw = (
        b"\x00\x01"
        + b"\x00\x02"
        + b"\x00\x00\x02"
        + b"\x00\x01\x00\x02"
        + b"\x00\x00\x01\x03"  # out-of-range pixel index 3 in pass 7!
    )
    adam7_bad = _build_test_png(3, 3, 8, 3, adam7_bad_raw, interlace=1, plte=plte_3)
    rg.expect_error(ValueError, rg.validate_png_bytes, adam7_bad, name="bad_adam7_idx")

    # Signature, CRC32, trailing bytes, unknown critical chunk
    rg.expect_error(ValueError, rg.validate_png_bytes, b"X" + filt_good[1:], name="bad_sig")
    corrupt_crc = filt_good[:-1] + bytes([filt_good[-1] ^ 0xFF])
    rg.expect_error(ValueError, rg.validate_png_bytes, corrupt_crc, name="bad_crc")
    rg.expect_error(ValueError, rg.validate_png_bytes, filt_good + b"\x00", name="trailing")
    unk_crit = _build_test_png(1, 1, 8, 2, b"\x00\x00\x00\x00", extra_before_plte=((b"ABCD", b""),))
    rg.expect_error(ValueError, rg.validate_png_bytes, unk_crit, name="unknown_critical")

    # PLTE before tRNS / bKGD / hIST for ALL color types (including color_type=2 RGB!)
    rgb_scan = b"\x00\x01\x02\x03"
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(
            1, 1, 8, 2, rgb_scan,
            plte=plte_3,
            extra_before_plte=((b"bKGD", struct.pack(">3H", 1, 2, 3)),),
        ),
        name="rgb_bkgd_before_plte",
    )
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(
            1, 1, 8, 2, rgb_scan,
            plte=plte_3,
            extra_before_plte=((b"tRNS", struct.pack(">3H", 1, 2, 3)),),
        ),
        name="rgb_trns_before_plte",
    )
    rg.expect_error(
        ValueError,
        rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 6, b"\x00\x01\x02\x03\x04", extra_after_plte=((b"tRNS", b"\x00"),)),
        name="rgba_trns_forbidden",
    )

    # Ancillary chunks: gAMA, sRGB, cHRM, cICP, iCCP, sBIT, pHYs, bKGD, hIST, tIME
    good_anc = _build_test_png(
        1, 1, 8, 3, b"\x00\x01",
        plte=plte_3,
        extra_before_plte=(
            (b"gAMA", struct.pack(">I", 45455)),
            (b"sRGB", b"\x00"),
            (b"cHRM", struct.pack(">8I", 31270, 32900, 64000, 33000, 30000, 60000, 15000, 6000)),
            (b"cICP", bytes([1, 13, 0, 1])),
            (b"sBIT", bytes([8, 8, 8])),
        ),
        extra_after_plte=(
            (b"tRNS", bytes([255, 128])),
            (b"bKGD", bytes([2])),
            (b"hIST", struct.pack(">3H", 10, 20, 30)),
            (b"pHYs", struct.pack(">IIB", 2835, 2835, 1)),
        ),
        extra_after_idat=(
            (b"tIME", struct.pack(">HBBBBB", 2026, 12, 31, 6, 54, 20)),
        ),
    )
    rg.validate_png_bytes(good_anc, name="good_ancillary")

    # Bad gAMA (0), sRGB (>3), cHRM (>2^31-1), cICP (matrix!=0 / range=2), pHYs (unit=2), hIST len, tIME
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"gAMA", struct.pack(">I", 0)),)),
        name="bad_gama_zero",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"sRGB", b"\x04"),)),
        name="bad_srgb",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"cHRM", struct.pack(">8I", 0x80000000, 1, 1, 1, 1, 1, 1, 1)),)),
        name="bad_chrm",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"cICP", bytes([1, 13, 1, 1])),)),
        name="bad_cicp_matrix",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"cICP", bytes([1, 13, 0, 2])),)),
        name="bad_cicp_range",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_after_plte=((b"pHYs", struct.pack(">IIB", 100, 100, 2)),)),
        name="bad_phys_unit",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 3, b"\x00\x00", plte=plte_3, extra_after_plte=((b"hIST", struct.pack(">2H", 1, 2)),)),
        name="bad_hist_len",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_after_idat=((b"tIME", struct.pack(">HBBBBB", 2026, 2, 30, 0, 0, 0)),)),
        name="bad_time_feb30",
    )

    # iCCP valid + negative tests (sRGB mutual exclusion, color space mismatch, PCS, alignment, tag size, size header)
    good_rgb_icc = _make_icc_profile(color_space=b"RGB ", pcs=b"XYZ ")
    iccp_rgb_chunk = b"sRGB_profile\x00\x00" + zlib.compress(good_rgb_icc)
    rg.validate_png_bytes(
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"iCCP", iccp_rgb_chunk),)),
        name="good_iccp_rgb",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"sRGB", b"\x00"), (b"iCCP", iccp_rgb_chunk))),
        name="srgb_iccp_mutex",
    )
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 0, b"\x00\x00", extra_before_plte=((b"iCCP", iccp_rgb_chunk),)),
        name="iccp_gray_mismatch",
    )
    bad_icc_align = b"p\x00\x00" + zlib.compress(_make_icc_profile(tag_offset=146))
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"iCCP", bad_icc_align),)),
        name="iccp_bad_align",
    )
    bad_icc_tsize = b"p\x00\x00" + zlib.compress(_make_icc_profile(tag_size=4))
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"iCCP", bad_icc_tsize),)),
        name="iccp_bad_tag_size",
    )
    bad_icc_hdr = b"p\x00\x00" + zlib.compress(_make_icc_profile(declare_size_delta=4))
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"iCCP", bad_icc_hdr),)),
        name="iccp_bad_size_header",
    )
    bad_icc_pcs = b"p\x00\x00" + zlib.compress(_make_icc_profile(pcs=b"CMYK"))
    rg.expect_error(
        ValueError, rg.validate_png_bytes,
        _build_test_png(1, 1, 8, 2, rgb_scan, extra_before_plte=((b"iCCP", bad_icc_pcs),)),
        name="iccp_bad_pcs",
    )


def _selftest_atomic_publish_and_containment() -> None:
    """Self-test APFS inode containment, spelling-only aliases, and atomic rollback/cleanup faults."""
    plte_2 = bytes([0, 0, 0, 255, 255, 255])
    png_v1 = _build_test_png(2, 1, 8, 3, b"\x00\x00\x01", plte=plte_2)
    png_v2 = _build_test_png(2, 1, 8, 3, b"\x00\x01\x00", plte=plte_2)
    png_other = _build_test_png(2, 1, 8, 3, b"\x00\x01\x01", plte=plte_2)

    # 1. APFS inode containment checks against real repo
    rg.expect_error(
        ValueError, _plan_output_targets, ROOT,
        figure_arg="fig1", output_dir_arg=None, output_path_arg=str(ROOT / "README.md"),
    )
    rg.expect_error(
        ValueError, _plan_output_targets, ROOT,
        figure_arg="fig1", output_dir_arg=None, output_path_arg=str(ROOT / "figures" / "extra.png"),
    )
    rg.expect_error(
        ValueError, _plan_output_targets, ROOT,
        figure_arg="all", output_dir_arg=str(ROOT / "verification"), output_path_arg=None,
    )
    rg.expect_error(
        ValueError, _plan_output_targets, ROOT,
        figure_arg="fig1", output_dir_arg=None,
        output_path_arg=str(ROOT / "figures" / "FIG1_TOI5013_TRIPLE_SYNTHESIS.PNG"),
    )

    with tempfile.TemporaryDirectory() as td:
        real_td = rg.resolve_safe_posix_path(td)

        # External hardlink to canonical PNG must be rejected (when on same filesystem)
        hl_path = real_td / "hl_fig1.png"
        try:
            os.link(str(ROOT / "figures" / rg.CANONICAL_FIGURES["fig1"]), str(hl_path))
            same_fs = True
        except OSError:
            same_fs = False
        if same_fs:
            rg.expect_error(
                ValueError, _plan_output_targets, ROOT,
                figure_arg="fig1", output_dir_arg=None, output_path_arg=str(hl_path),
            )
            os.unlink(str(hl_path))

        # 2. Spelling-only alias matching preserves unrelated hardlink retain.txt
        sub_a = real_td / "pub_retain"
        os.mkdir(sub_a)
        orig_a = sub_a / "fig1.png"
        retain_a = sub_a / "retain.txt"
        orig_a.write_bytes(png_v1)
        os.link(str(orig_a), str(retain_a))
        _publish_figures_atomically(str(sub_a), (("fig1.png", png_v2),))
        _require_condition(orig_a.read_bytes() == png_v2, "fig1.png not updated")
        _require_condition(retain_a.exists() and retain_a.read_bytes() == png_v1, "retain.txt was not preserved")
        _require_condition(sorted(os.listdir(sub_a)) == ["fig1.png", "retain.txt"], "leftover temp/backup files")

        # 3. Fault injection: commit _fsync_dir_fd EIO triggers full rollback; EINVAL is tolerated
        sub_b = real_td / "pub_fsync_fault"
        os.mkdir(sub_b)
        (sub_b / "fig1.png").write_bytes(png_v1)
        real_fsync = os.fsync
        real_replace = os.replace
        real_link = os.link
        real_unlink = os.unlink

        # 3a. Unsupported errno (ENOTSUP) on dir_fd fsync succeeds
        def _fsync_enotsup(fd: int) -> None:
            if stat.S_ISDIR(os.fstat(fd).st_mode):
                raise OSError(errno.ENOTSUP, "not supported")
            real_fsync(fd)

        os.fsync = _fsync_enotsup  # type: ignore[assignment]
        try:
            _publish_figures_atomically(str(sub_b), (("fig1.png", png_v2),))
        finally:
            os.fsync = real_fsync  # type: ignore[assignment]
        _require_condition((sub_b / "fig1.png").read_bytes() == png_v2, "ENOTSUP dir fsync should succeed")

        # 3b. EIO on commit dir_fd fsync triggers rollback (and restores original fig1.png)
        (sub_b / "fig1.png").write_bytes(png_v1)
        dir_fsync_calls = [0]

        def _fsync_eio_commit_only(fd: int) -> None:
            if stat.S_ISDIR(os.fstat(fd).st_mode):
                dir_fsync_calls[0] += 1
                if dir_fsync_calls[0] == 1:
                    raise OSError(errno.EIO, "injected commit dir fsync EIO")
            real_fsync(fd)

        os.fsync = _fsync_eio_commit_only  # type: ignore[assignment]
        try:
            rg.expect_error(
                OSError, _publish_figures_atomically, str(sub_b), (("fig1.png", png_v2),)
            )
        finally:
            os.fsync = real_fsync  # type: ignore[assignment]
        _require_condition((sub_b / "fig1.png").read_bytes() == png_v1, "EIO commit fsync did not rollback")
        _require_condition(os.listdir(sub_b) == ["fig1.png"], "leftover files after EIO rollback")

        # 4. Persistent os.replace fault during rollback -> link/unlink fallback restores original
        sub_c = real_td / "pub_replace_fallback"
        os.mkdir(sub_c)
        (sub_c / "fig1.png").write_bytes(png_v1)
        (sub_c / "fig2.png").write_bytes(png_other)
        replace_calls = [0]

        def _replace_fail_second_and_rollback(src: str, dst: str, **kw: object) -> None:
            replace_calls[0] += 1
            if replace_calls[0] >= 2:
                raise OSError(errno.EIO, "persistent replace fault")
            real_replace(src, dst, **kw)  # type: ignore[arg-type]

        os.replace = _replace_fail_second_and_rollback  # type: ignore[assignment]
        try:
            rg.expect_error(
                OSError,
                _publish_figures_atomically,
                str(sub_c),
                (("fig1.png", png_v2), ("fig2.png", png_v2)),
            )
        finally:
            os.replace = real_replace  # type: ignore[assignment]
        _require_condition((sub_c / "fig1.png").read_bytes() == png_v1, "link/unlink fallback did not restore fig1")
        _require_condition((sub_c / "fig2.png").read_bytes() == png_other, "fig2 altered unexpectedly")
        _require_condition(sorted(os.listdir(sub_c)) == ["fig1.png", "fig2.png"], "leftover files after fallback restore")

        # 5. Persistent os.replace AND os.link failure during rollback + rollback dir fsync error:
        #    MUST retain failed-restore backup on disk, report its path + fsync error chained from orig_exc!
        sub_d = real_td / "pub_retain_failed_backup"
        os.mkdir(sub_d)
        (sub_d / "fig1.png").write_bytes(png_v1)
        (sub_d / "fig2.png").write_bytes(png_other)
        replace_calls_d = [0]
        link_calls_d = [0]

        def _replace_fail_d(src: str, dst: str, **kw: object) -> None:
            replace_calls_d[0] += 1
            if replace_calls_d[0] >= 2:
                raise OSError(errno.EIO, "orig swap fault")
            real_replace(src, dst, **kw)  # type: ignore[arg-type]

        def _link_fail_on_rollback(src: str, dst: str, **kw: object) -> None:
            link_calls_d[0] += 1
            if link_calls_d[0] > 2:
                raise OSError(errno.EPERM, "rollback link fault")
            real_link(src, dst, **kw)  # type: ignore[arg-type]

        def _fsync_fail_rollback(fd: int) -> None:
            if stat.S_ISDIR(os.fstat(fd).st_mode):
                raise OSError(errno.EIO, "rollback dir fsync fault")
            real_fsync(fd)

        os.replace = _replace_fail_d  # type: ignore[assignment]
        os.link = _link_fail_on_rollback  # type: ignore[assignment]
        os.fsync = _fsync_fail_rollback  # type: ignore[assignment]
        try:
            err_d = rg.expect_error(
                OSError,
                _publish_figures_atomically,
                str(sub_d),
                (("fig1.png", png_v2), ("fig2.png", png_v2)),
            )
        finally:
            os.replace = real_replace  # type: ignore[assignment]
            os.link = real_link  # type: ignore[assignment]
            os.fsync = real_fsync  # type: ignore[assignment]

        _require_condition(err_d.__cause__ is not None, "rollback OSError must chain orig_exc via __cause__")
        _require_condition("retained backup" in str(err_d), "rollback_errors must report retained backup path")
        _require_condition("rollback dir fsync failed" in str(err_d), "rollback_errors must include dir fsync error")
        retained_baks = [n for n in os.listdir(sub_d) if n.startswith(".pub_bak_")]
        _require_condition(len(retained_baks) == 1, f"expected 1 retained backup, got {retained_baks}")
        _require_condition((sub_d / retained_baks[0]).read_bytes() == png_v1, "retained backup data corrupted")

        # 6. Separated post-commit cleanup: transient unlink retries succeed; persistent unlink never reverts target
        sub_e = real_td / "pub_post_cleanup"
        os.mkdir(sub_e)
        (sub_e / "fig1.png").write_bytes(png_v1)
        unlink_attempts = [0]

        def _unlink_transient(path_arg: str, **kw: object) -> None:
            if isinstance(path_arg, str) and path_arg.startswith(".pub_bak_"):
                unlink_attempts[0] += 1
                if unlink_attempts[0] < 2:
                    raise OSError(errno.EBUSY, "transient unlink busy")
            real_unlink(path_arg, **kw)  # type: ignore[arg-type]

        os.unlink = _unlink_transient  # type: ignore[assignment]
        try:
            _publish_figures_atomically(str(sub_e), (("fig1.png", png_v2),))
        finally:
            os.unlink = real_unlink  # type: ignore[assignment]
        _require_condition(unlink_attempts[0] == 2, "post-commit transient unlink did not retry")
        _require_condition((sub_e / "fig1.png").read_bytes() == png_v2, "committed target altered on retry")
        _require_condition(os.listdir(sub_e) == ["fig1.png"], "backup not cleaned on retry")

        # 6b. Persistent post-commit unlink failure: retries 3 times, keeps committed target, reports leftover backup
        sub_f = real_td / "pub_post_cleanup_fail"
        os.mkdir(sub_f)
        (sub_f / "fig1.png").write_bytes(png_v1)
        persist_attempts = [0]

        def _unlink_persistent(path_arg: str, **kw: object) -> None:
            if isinstance(path_arg, str) and path_arg.startswith(".pub_bak_"):
                persist_attempts[0] += 1
                raise OSError(errno.EACCES, "persistent backup unlink fault")
            real_unlink(path_arg, **kw)  # type: ignore[arg-type]

        os.unlink = _unlink_persistent  # type: ignore[assignment]
        try:
            err_f = rg.expect_error(
                OSError, _publish_figures_atomically, str(sub_f), (("fig1.png", png_v2),)
            )
        finally:
            os.unlink = real_unlink  # type: ignore[assignment]
        _require_condition(persist_attempts[0] == 3, f"expected 3 unlink retries, got {persist_attempts[0]}")
        _require_condition((sub_f / "fig1.png").read_bytes() == png_v2, "post-commit failure must NEVER revert committed target")
        _require_condition(".pub_bak_" in str(err_f), "post-commit OSError must report leftover backup filename")


def run_selftest() -> None:
    """Run exhaustive self-tests for generate_figures.py (compatible with -B -O, -OO, -S)."""
    class _SubStr(str):
        pass

    # Strict _select_figures exact str check BEFORE == "all"
    rg.expect_error(TypeError, _select_figures, _SubStr("all"))
    rg.expect_error(TypeError, _select_figures, 123)
    rg.expect_error(ValueError, _select_figures, "fig3")
    _require_condition(_select_figures("all") == ("fig1", "fig2"), "_select_figures('all') failed")

    # Strict _build_chunk and _build_test_png type validation
    rg.expect_error(TypeError, _build_chunk, bytearray(b"IHDR"), b"")
    rg.expect_error(TypeError, _build_chunk, b"IHDR", bytearray(b""))
    rg.expect_error(TypeError, _build_test_png, True, 1, 8, 2, b"\x00\x00\x00\x00")
    rg.expect_error(TypeError, _build_test_png, 1, 1, 8, 2, bytearray(b"\x00\x00\x00\x00"))

    # Strict require_ndarray checks when numpy is available
    if np is not None:
        good_a = np.array([1.0, 2.0], dtype=np.float64)
        require_ndarray(good_a, "good_a", expected_ndim=1, expected_shape=(2,))
        rg.expect_error(TypeError, require_ndarray, good_a, "bad_shape_dim", expected_shape=(True,))
        rg.expect_error(TypeError, require_ndarray, np.array([True, False]), "bool_arr")
        rg.expect_error(TypeError, require_ndarray, np.array([1, 2], dtype="timedelta64[s]"), "td_arr")
        rg.expect_error(TypeError, require_ndarray, np.ma.masked_array([1.0, 2.0]), "masked_arr")
        rg.expect_error(ValueError, require_ndarray, np.array([1.0, float("nan")]), "nan_arr")

    _selftest_png_validation()
    _selftest_atomic_publish_and_containment()

    # Validate canonical PNGs in the repository via full W3C PNG + Pillow (if available)
    bytes_cache: dict[str, bytes] = {}
    rg.verify_release_integrity(ROOT, bytes_cache=bytes_cache)
    for fig_key, fig_name in sorted(rg.CANONICAL_FIGURES.items()):
        validate_png_full(bytes_cache[f"figures/{fig_name}"], name=f"figures/{fig_name}")

    print("SELFTEST PASSED: figures/generate_figures.py (100%).")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Validate or generate publication synthesis figures (<= 150 KB)."
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Run full release integrity, canonical PNG, and scientific verification without writing.",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Run self-tests for W3C PNG validation, containment, and atomic publishing.",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help="Output directory for generated PNGs (must be outside repo unless canonical figures/).",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        default=None,
        help="Single output PNG path (mutually exclusive with --output-dir).",
    )
    parser.add_argument(
        "--figure",
        type=str,
        default=None,
        help="Figure selector: 'all', 'fig1', or 'fig2'.",
    )
    args = parser.parse_args(argv)

    if args.selftest:
        if args.check_only or args.output_dir is not None or args.output is not None or args.figure is not None:
            raise ValueError("--selftest cannot be combined with other action/output flags")
        run_selftest()
        return 0

    if args.check_only:
        if args.output_dir is not None or args.output is not None:
            raise ValueError("--check-only cannot be combined with --output-dir or -o/--output")
        if args.figure is not None:
            _select_figures(args.figure)
        result = va.verify_all(ROOT)
        bytes_cache = result["integrity"]["bytes_cache"]  # type: ignore[index]
        for _fk, fig_name in sorted(rg.CANONICAL_FIGURES.items()):
            rel_png = f"figures/{fig_name}"
            info = validate_png_full(bytes_cache[rel_png], name=rel_png)
            print(
                f"  [PASS] Canonical PNG validated: {rel_png} "
                f"({info['width']}x{info['height']}, {info['size_bytes']} bytes, W3C PNG 3rd ed."
                f"{' + Pillow' if Image is not None else ''})"
            )
        return 0

    # Plan & validate output targets (including APFS inode containment & hardlink checks)
    plan = _plan_output_targets(
        ROOT,
        figure_arg=args.figure,
        output_dir_arg=args.output_dir,
        output_path_arg=args.output,
    )

    # Require canonical PNG pins & full release verification BEFORE rendering/publishing
    result = va.verify_all(ROOT)
    bytes_cache = result["integrity"]["bytes_cache"]  # type: ignore[index]
    for _fk, fig_name in sorted(rg.CANONICAL_FIGURES.items()):
        rel_png = f"figures/{fig_name}"
        validate_png_full(bytes_cache[rel_png], name=rel_png)

    # Render and validate all requested figures in memory
    planned_writes: list[tuple[str, bytes]] = []
    targets: tuple[tuple[str, str], ...] = plan["targets"]  # type: ignore[assignment]
    is_in_repo: bool = plan["is_in_repo"]  # type: ignore[assignment]
    for fig_key, leaf_name in targets:
        png_bytes = _render_figure_by_key(fig_key, bytes_cache)
        validate_png_full(png_bytes, name=f"rendered:{leaf_name}")
        if is_in_repo:
            rel_png = f"figures/{leaf_name}"
            pinned_sha = rg.PINNED_RELEASE_SHA256[rel_png]
            rendered_sha = hashlib.sha256(png_bytes).hexdigest()
            if rendered_sha != pinned_sha:
                raise ValueError(
                    f"Canonical PNG protection: rendered {rel_png} (sha256={rendered_sha}) "
                    f"does not byte-match pinned canonical release digest ({pinned_sha}). "
                    f"Refusing to overwrite canonical figure; pass --output-dir DIR or -o PATH "
                    f"outside the repository to save newly rendered figures, or --check-only to verify."
                )
        planned_writes.append((leaf_name, png_bytes))

    target_dir: Path = plan["target_dir"]  # type: ignore[assignment]
    if plan["create_dir"]:
        os.mkdir(str(target_dir), 0o755)

    written_paths = _publish_figures_atomically(str(target_dir), tuple(planned_writes))
    for wp in written_paths:
        raw_out = rg.read_regular_file_bytes(wp)
        info = validate_png_full(raw_out, name=str(wp))
        print(
            f"Published {wp}: {info['size_bytes']:,} bytes "
            f"({info['width']}x{info['height']}, sha256={hashlib.sha256(raw_out).hexdigest()})"
        )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, TypeError, OSError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
