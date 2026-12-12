"""
Data repository download functionality for AmpliconSuite-pipeline
"""
import logging
import os
import sys
import tarfile
import time


DATA_REPO_BASE_URL = "https://refs.ampliconrepository.org/data/module_support_files/AmpliconArchitect/"

# Freshness-check tuning
REPO_CHECK_TTL = 86400        # seconds to trust an "up to date" verdict before re-checking (24h)
REPO_CHECK_NETFAIL_TTL = 3600  # seconds to wait before re-attempting after a network failure (1h)
REPO_CHECK_TIMEOUT = 5         # seconds to wait on the network before giving up
REPO_CHECK_CACHE_NAME = ".repo_check_cache"  # stored at the top of $AA_DATA_REPO


class RepoDownloadError(Exception):
    """A data repo download or install step failed. The installed repo is left as it was."""


# Space needed to unpack a bundle, as a multiple of the tarball size, checked before downloading. The exact size
# is checked again from the tarball's contents before unpacking.
UNPACK_SPACE_FACTOR = 3
DOWNLOAD_TIMEOUT = 60  # seconds a stalled connection may stay silent


def _format_gb(n_bytes):
    return "{:.1f} GB".format(n_bytes / (1024 ** 3))


def _fetch_text(url):
    import urllib.request  # here because python2 not work with it
    try:
        with urllib.request.urlopen(url, timeout=DOWNLOAD_TIMEOUT) as response:
            return response.read().decode("utf-8")
    except Exception as e:
        raise RepoDownloadError("Could not download " + url + ": " + str(e))


def _content_length(url):
    """The size the server reports for url, or 0 if it reports none."""
    import urllib.request
    request = urllib.request.Request(url, method="HEAD")
    try:
        with urllib.request.urlopen(request, timeout=DOWNLOAD_TIMEOUT) as response:
            return int(response.headers.get("Content-Length") or 0)
    except Exception as e:
        raise RepoDownloadError("Could not reach " + url + ": " + str(e))


def _download(url, dest_path):
    """Download url to dest_path with a progress bar and return the md5 of the bytes received."""
    import hashlib
    import urllib.request
    md5 = hashlib.md5()
    try:
        response = urllib.request.urlopen(url, timeout=DOWNLOAD_TIMEOUT)
    except Exception as e:
        raise RepoDownloadError("Could not download " + url + ": " + str(e))

    with response:
        total = int(response.headers.get("Content-Length") or 0)
        print("\nDownloading " + url + (" (" + _format_gb(total) + ")" if total else ""))
        done = 0
        last_report = 0.0
        bar_width = 40
        with open(dest_path, "wb") as outfile:
            while True:
                try:
                    chunk = response.read(1 << 20)
                except Exception as e:
                    raise RepoDownloadError("Download of " + url + " failed after " + _format_gb(done) + ": " + str(e))
                if not chunk:
                    break
                outfile.write(chunk)
                md5.update(chunk)
                done += len(chunk)
                now = time.time()
                if now - last_report >= 0.5:
                    last_report = now
                    if total:
                        frac = min(done / total, 1.0)
                        filled = int(bar_width * frac)
                        sys.stdout.write("\r  [{}] {:5.1f}%  {:.1f}/{:.1f} MB".format(
                            '#' * filled + '-' * (bar_width - filled), frac * 100, done / 1024 ** 2, total / 1024 ** 2))
                    else:
                        sys.stdout.write("\r  Downloaded: {:.1f} MB".format(done / 1024 ** 2))
                    sys.stdout.flush()

    sys.stdout.write("\n")
    if total and done != total:
        raise RepoDownloadError("Download of " + url + " stopped early: received " + str(done) + " of " + str(total)
                                + " bytes.")
    return md5.hexdigest()


def _checked_members(tar, ref_dir):
    """
    List the tarball's members, refusing anything other than plain files and folders under ref_dir/. Clears
    setuid, setgid and sticky bits. Returns (members, unpacked size in bytes).
    """
    members = tar.getmembers()
    size = 0
    for member in members:
        name = os.path.normpath(member.name)
        if os.path.isabs(member.name) or not (name == ref_dir or name.startswith(ref_dir + "/")):
            raise RepoDownloadError("The download contains an unexpected path, " + member.name + ", outside "
                                    + ref_dir + "/. Nothing was installed.")
        if not (member.isfile() or member.isdir()):
            raise RepoDownloadError("The download contains a link or special file, " + member.name
                                    + ". Nothing was installed.")
        member.mode &= 0o777
        size += member.size

    if not any(os.path.normpath(m.name) == ref_dir + "/file_list.txt" for m in members):
        raise RepoDownloadError("The download has no " + ref_dir + "/file_list.txt. Nothing was installed.")

    return members, size


def _files_only_in(old_dir, new_dir):
    """Relative paths of files in old_dir that new_dir does not have."""
    extra = []
    for root, _, files in os.walk(old_dir):
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), old_dir)
            if not os.path.lexists(os.path.join(new_dir, rel)):
                extra.append(rel)
    return sorted(extra)


def _remove_path(path):
    import shutil
    if os.path.isdir(path) and not os.path.islink(path):
        shutil.rmtree(path)
    elif os.path.lexists(path):
        os.remove(path)


def _write_text_atomic(path, text):
    tmp = path + ".tmp"
    with open(tmp, "w") as outfile:
        outfile.write(text)
    os.replace(tmp, path)


def install_repo(AA_REPO, variant):
    """
    Download one data repo bundle (e.g. 'GRCh38' or 'GRCh38_indexed') and install it into AA_REPO.

    The tarball is checked against the published md5 and unpacked into a staging folder next to the installed
    repo, which is swapped out only once the new one is complete. The local '<variant>_md5sum.txt' is written last,
    so the freshness check never reports a version that was not installed. Nothing from the old folder is kept,
    including files a user or PAA added there, such as a BWA index built for alignment. Raises RepoDownloadError on
    failure, with the installed repo unchanged.
    """
    import shutil

    # The '_indexed' bundle unpacks to the same folder as the plain one.
    ref_dir = variant[:-len("_indexed")] if variant.endswith("_indexed") else variant
    base_url = DATA_REPO_BASE_URL + variant
    target = os.path.join(AA_REPO, ref_dir)
    part = os.path.join(AA_REPO, "." + variant + ".tar.gz.part")
    staging = os.path.join(AA_REPO, "." + ref_dir + ".staging")
    old = os.path.join(AA_REPO, "." + ref_dir + ".old")

    # Leftovers from an interrupted earlier download of this reference. If it stopped mid-swap, the old folder
    # is the only copy, so put it back.
    if os.path.isdir(old) and not os.path.lexists(target):
        os.rename(old, target)
    for path in (part, staging, old):
        _remove_path(path)

    print("Downloading " + variant + " into " + AA_REPO)
    md5_text = _fetch_text(base_url + "_md5sum.txt")
    try:
        published_md5 = md5_text.split()[0].strip().lower()
    except IndexError:
        raise RepoDownloadError("The published md5 file for " + variant + " is empty.")

    if os.path.isdir(target):
        local_md5 = _read_md5_token(os.path.join(AA_REPO, variant + "_md5sum.txt"))
        if local_md5 and local_md5 == published_md5:
            print("The installed " + ref_dir + " repo already matches the published version. It will be "
                  "downloaded again and replaced.")
        elif local_md5:
            print("The installed " + ref_dir + " repo is OUT OF DATE (md5 differs from the published version). "
                  "It will be replaced with the newer version once the download is complete.")
        else:
            print("An installed " + ref_dir + " repo of unknown version will be replaced once the download is "
                  "complete.")

    tar_size = _content_length(base_url + ".tar.gz")
    free = shutil.disk_usage(AA_REPO).free
    if tar_size and free < tar_size * UNPACK_SPACE_FACTOR:
        raise RepoDownloadError("Not enough free space in " + AA_REPO + " for " + variant + ": about "
                                + _format_gb(tar_size * UNPACK_SPACE_FACTOR) + " is needed to download and unpack "
                                "it, and " + _format_gb(free) + " is free.")

    try:
        got_md5 = _download(base_url + ".tar.gz", part)
        if got_md5 != published_md5:
            raise RepoDownloadError("The downloaded " + variant + ".tar.gz has md5 " + got_md5 + ", but the "
                                    "published md5 is " + published_md5 + ". The download may be corrupt, or the "
                                    "bundle may have been updated during the download. Please try again.")
        print("md5 matches the published version (" + published_md5 + "). Unpacking...")

        os.mkdir(staging)
        with tarfile.open(part, "r:gz") as tar:
            members, unpacked_size = _checked_members(tar, ref_dir)
            free = shutil.disk_usage(AA_REPO).free
            if free < unpacked_size:
                raise RepoDownloadError("Not enough free space in " + AA_REPO + " to unpack " + variant + ": it "
                                        "needs " + _format_gb(unpacked_size) + ", and " + _format_gb(free)
                                        + " is free.")
            # Members were checked above. 'fully_trusted' keeps the bundle's file modes, as before Python 3.14.
            if hasattr(tarfile, "fully_trusted_filter"):
                tar.extractall(staging, members=members, filter="fully_trusted")
            else:
                tar.extractall(staging, members=members)
        os.remove(part)
    except BaseException:
        _remove_path(part)
        _remove_path(staging)
        raise

    new_dir = os.path.join(staging, ref_dir)
    try:
        if os.path.lexists(target):
            os.rename(target, old)
        os.rename(new_dir, target)
    except OSError as e:
        if os.path.isdir(old) and not os.path.lexists(target):
            os.rename(old, target)
        _remove_path(staging)
        raise RepoDownloadError("Could not move the new " + ref_dir + " repo into place: " + str(e)
                                + ". The installed repo is unchanged.")

    dropped = _files_only_in(old, target) if os.path.isdir(old) else []

    # Record the installed version, and drop the other variant's md5 file, which no longer describes this folder.
    _write_text_atomic(os.path.join(AA_REPO, variant + "_md5sum.txt"), md5_text)
    for other in (ref_dir, ref_dir + "_indexed"):
        if other != variant:
            _remove_path(os.path.join(AA_REPO, other + "_md5sum.txt"))

    _remove_path(old)
    _remove_path(staging)

    if dropped:
        shown = dropped[:10]
        more = len(dropped) - len(shown)
        print("Removed " + str(len(dropped)) + " file(s) from the old " + ref_dir + " folder that the new version "
              "does not include: " + ", ".join(shown) + (" and " + str(more) + " more" if more > 0 else "") + ".")
    print("Installed " + variant + " (md5 " + published_md5 + ") in " + target)


def handle_repo_download(args, AA_REPO):
    """Handle data repository download and exit"""
    for variant in args.download_repo:
        try:
            install_repo(AA_REPO, variant)
        except RepoDownloadError as e:
            sys.stderr.write("\nError: " + str(e) + "\n")
            sys.exit(1)

    print("Finished")
    unindexed = [v for v in args.download_repo if not v.endswith("_indexed")
                 and v + "_indexed" not in args.download_repo]
    if unindexed:
        print("\nNote: " + ", ".join(unindexed) + (" has" if len(unindexed) == 1 else " have") + " no BWA index. "
              "If you will align reads with AmpliconSuite-pipeline, download "
              + ", ".join(v + "_indexed" for v in unindexed) + " instead, which includes one.")
    sys.exit(0)


def _read_md5_token(path):
    """Read the md5 hash (first whitespace-delimited token) from an md5sum.txt-style file/URL content."""
    try:
        with open(path) as infile:
            return infile.read().split()[0].strip()
    except (IOError, OSError, IndexError):
        return None


def _local_md5_variant(AA_REPO, ref):
    """
    Determine which data-repo variant the user has locally, based on which '<ref>_md5sum.txt' file is present
    at the top of $AA_DATA_REPO. Returns (variant, local_md5) where variant is e.g. 'GRCh38' or 'GRCh38_indexed',
    or (None, None) if no md5sum file is present (a very old or manually-installed repo).
    """
    for variant in (ref + "_indexed", ref):
        local_md5_path = os.path.join(AA_REPO, variant + "_md5sum.txt")
        if os.path.isfile(local_md5_path):
            return variant, _read_md5_token(local_md5_path)

    return None, None


def _fetch_remote_md5(variant):
    """Fetch the remote md5 hash for a data-repo variant. Returns the hash string, or None on any failure."""
    import urllib.request  # local import: python2 compatibility
    url = DATA_REPO_BASE_URL + variant + "_md5sum.txt"
    try:
        with urllib.request.urlopen(url, timeout=REPO_CHECK_TIMEOUT) as response:
            return response.read().decode("utf-8").split()[0].strip()
    except Exception:
        return None


def _read_check_cache(AA_REPO):
    """Read the freshness-check cache. Returns {key: (status, value, timestamp)}."""
    cache = {}
    cache_path = os.path.join(AA_REPO, REPO_CHECK_CACHE_NAME)
    try:
        with open(cache_path) as infile:
            for line in infile:
                fields = line.split()
                if len(fields) == 4:
                    key, status, value, ts = fields
                    try:
                        cache[key] = (status, value, float(ts))
                    except ValueError:
                        continue
    except (IOError, OSError):
        pass

    return cache


def _write_check_cache(AA_REPO, cache):
    """
    Persist the freshness-check cache. Best-effort: a read-only repo simply means we re-check next time.

    The cache is written to a temporary file and renamed into place, so concurrent runs never read a partial file,
    and a cache file left by another user (e.g. root in a container) is replaced rather than blocking the write. When
    running as root, the file is given to the owner of $AA_DATA_REPO so it does not leave a root-owned file there.
    """
    import tempfile
    cache_path = os.path.join(AA_REPO, REPO_CHECK_CACHE_NAME)
    tmp_path = None
    try:
        fd, tmp_path = tempfile.mkstemp(prefix=REPO_CHECK_CACHE_NAME + ".", dir=AA_REPO)
        with os.fdopen(fd, 'w') as outfile:
            for key, (status, value, ts) in cache.items():
                outfile.write("{} {} {} {}\n".format(key, status, value, ts))
        os.chmod(tmp_path, 0o664)
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            repo_stat = os.stat(AA_REPO)
            os.chown(tmp_path, repo_stat.st_uid, repo_stat.st_gid)
        os.replace(tmp_path, cache_path)
        tmp_path = None
    except (IOError, OSError):
        pass
    finally:
        if tmp_path is not None:
            try:
                os.remove(tmp_path)
            except OSError:
                pass


def _local_last_updated(AA_REPO, ref):
    """Return the human-readable construction date of the local repo for messaging, or None."""
    try:
        with open(os.path.join(AA_REPO, ref, "last_updated.txt")) as infile:
            return infile.read().strip()
    except (IOError, OSError):
        return None


def log_repo_version(AA_REPO, ref):
    """
    Log which build of the $AA_DATA_REPO genome is in use and return it for the run metadata.

    The identifier is the md5 of the published bundle, read from the '<ref>[_indexed]_md5sum.txt' file that
    '--download_repo' stores next to the genome directory; the date comes from '<ref>/last_updated.txt'.
    A repo installed by hand may have neither, which is reported as unknown.
    """
    last_updated = _local_last_updated(AA_REPO, ref)
    variant, local_md5 = _local_md5_variant(AA_REPO, ref)
    if last_updated:
        logging.info(ref + " data repo constructed on " + last_updated)
    if local_md5:
        logging.info("Data repo version: " + variant + " md5 " + local_md5)
    else:
        logging.info("Data repo version: unknown (no " + ref + "_md5sum.txt or " + ref + "_indexed_md5sum.txt in "
                     "$AA_DATA_REPO)")
    return {"AA_data_repo_bundle": variant or "NA", "AA_data_repo_md5": local_md5 or "NA",
            "AA_data_repo_last_updated": last_updated or "NA"}


def check_repo_freshness(AA_REPO, ref, strict=False):
    """
    Compare the locally-installed $AA_DATA_REPO for `ref` against the latest version hosted online and warn the
    user (or exit, if strict) when it is out of date.

    The comparison uses the small '<ref>_md5sum.txt' files: the one stored locally at download time vs. a freshly
    fetched remote copy. Results are cached in $AA_DATA_REPO/.repo_check_cache so that an up-to-date repo only
    incurs one network call per REPO_CHECK_TTL window. An out-of-date repo is NOT cached, so the warning fires on
    every run until the user updates. The check always fails open: any network error is a soft note, never a block.
    """
    last_updated = _local_last_updated(AA_REPO, ref)
    variant, local_md5 = _local_md5_variant(AA_REPO, ref)

    # Case: neither an md5sum nor a last_updated.txt -> a repo predating version tracking entirely.
    if variant is None and last_updated is None:
        msg = ("Your $AA_DATA_REPO for " + ref + " predates data-repo version tracking and is very likely out of "
               "date. Please re-download it with '--download_repo " + ref + "' (or '" + ref + "_indexed').")
        _emit_staleness(msg, strict)
        return

    # Case: we have a last_updated.txt but no md5sum.txt -> can't do the comparison; soft, non-blocking note.
    if variant is None:
        logging.warning("Could not verify whether your $AA_DATA_REPO for " + ref + " is up to date (no "
                        "'" + ref + "_md5sum.txt' found). If you did not download it via '--download_repo', consider "
                        "re-downloading to enable update checks. Use --no_repo_check to silence this.\n")
        return

    key = variant
    now = time.time()
    cache = _read_check_cache(AA_REPO)
    cached = cache.get(key)
    if cached:
        status, value, ts = cached
        # Trust a recent "up to date" verdict only if the local content is unchanged since we confirmed it.
        if status == "ok" and value == local_md5 and (now - ts) < REPO_CHECK_TTL:
            return
        # Avoid hammering an unreachable server after a recent network failure.
        if status == "netfail" and (now - ts) < REPO_CHECK_NETFAIL_TTL:
            return

    remote_md5 = _fetch_remote_md5(variant)
    if remote_md5 is None:
        logging.info("Could not reach the data-repo server to check for updates; continuing. "
                     "Use --no_repo_check to disable this check.\n")
        cache[key] = ("netfail", "na", now)
        _write_check_cache(AA_REPO, cache)
        return

    if local_md5 == remote_md5:
        cache[key] = ("ok", local_md5, now)
        _write_check_cache(AA_REPO, cache)
        return

    # Out of date: warn (or exit) every run, and do NOT cache an "ok" verdict.
    date_note = (" (last updated " + last_updated + ")") if last_updated else ""
    msg = ("Your $AA_DATA_REPO for " + ref + date_note + " is OUT OF DATE -- a newer version is available online. "
           "Update it by running: AmpliconSuite-pipeline.py --download_repo " + variant)
    _emit_staleness(msg, strict)


def _emit_staleness(msg, strict):
    """Emit a data-repo staleness message as a hard error (strict) or a warning, with the disable hint appended."""
    hint = " (To skip this check, pass --no_repo_check or set AS_NO_REPO_CHECK=1.)"
    if strict:
        logging.error(msg + hint + "\n")
        sys.exit(1)
    else:
        logging.warning(msg + hint + "\n")
