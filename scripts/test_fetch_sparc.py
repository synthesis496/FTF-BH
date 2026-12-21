import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import URLError
from zipfile import ZipFile

import fetch_sparc
from fetch_sparc import extract_rotmod


def make_archive(entries):
    data = io.BytesIO()
    with ZipFile(data, "w") as archive:
        for name, contents in entries:
            archive.writestr(name, contents)
    return data.getvalue()


class FetchSparcTests(unittest.TestCase):
    def test_main_downloads_to_configured_directory(self):
        archive = make_archive([("nested/one.dat", "one")])
        with tempfile.TemporaryDirectory() as temporary:
            response = io.BytesIO(archive)
            with patch.object(fetch_sparc, "OUTPUT_DIR", Path(temporary)), \
                    patch.object(fetch_sparc, "urlopen", return_value=response) as download, \
                    patch("sys.argv", ["fetch_sparc.py", "--subset", "1"]):
                fetch_sparc.main()
            download.assert_called_once()
            request = download.call_args.args[0]
            self.assertEqual(request.full_url,
                             "https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1")
            self.assertEqual(request.get_header("User-agent"), fetch_sparc.USER_AGENT)
            self.assertEqual(download.call_args.kwargs,
                             {"timeout": fetch_sparc.DOWNLOAD_TIMEOUT})
            self.assertEqual((Path(temporary) / "one.dat").read_text(), "one")

    def test_primary_failure_uses_fallback_with_user_agent(self):
        correction = b"corrected NGC0891"
        archive = make_archive([
            ("RCFM/data/Sparc/Rotmod_LTG/NGC0891_rotmod.dat", "malformed"),
            ("RCFM/data/Sparc/Rotmod_LTG/one.dat", "one"),
            ("RCFM/unrelated/hidden.dat", "hidden"),
        ])
        responses = [URLError("offline"), URLError("offline"),
                     io.BytesIO(archive), io.BytesIO(correction)]
        with tempfile.TemporaryDirectory() as temporary:
            with (patch.object(fetch_sparc, "OUTPUT_DIR", Path(temporary)),
                  patch.object(fetch_sparc, "GITHUB_CORRECTION_SHA256",
                               hashlib.sha256(correction).hexdigest()),
                  patch.object(fetch_sparc, "urlopen",
                               side_effect=responses) as download,
                  patch.object(fetch_sparc.time, "sleep"),
                  patch("sys.argv", ["fetch_sparc.py"])):
                fetch_sparc.main()
            requests = [call.args[0] for call in download.call_args_list]
            self.assertEqual([request.full_url for request in requests],
                             [fetch_sparc.ARCHIVE_URL, fetch_sparc.ARCHIVE_URL,
                              fetch_sparc.GITHUB_MIRROR_URL,
                              fetch_sparc.GITHUB_CORRECTION_URL])
            self.assertTrue(all(request.get_header("User-agent") == fetch_sparc.USER_AGENT
                                for request in requests))
            self.assertEqual((Path(temporary) / "one.dat").read_text(), "one")
            self.assertEqual((Path(temporary) / "NGC0891_rotmod.dat").read_bytes(), correction)
            self.assertFalse((Path(temporary) / "hidden.dat").exists())

    def test_network_failure_is_distinguished_from_invalid_archive(self):
        with patch("sys.argv", ["fetch_sparc.py"]), \
                patch.object(fetch_sparc, "urlopen", side_effect=URLError("offline")) as download, \
                patch.object(fetch_sparc.time, "sleep"):
            with self.assertRaises(SystemExit) as result:
                fetch_sparc.main()
            self.assertEqual(result.exception.code, 75)
            self.assertEqual(download.call_count, 3 * fetch_sparc.DOWNLOAD_ATTEMPTS)
        def bad_archive(*args, **kwargs):
            return io.BytesIO(b"bad zip")

        with patch("sys.argv", ["fetch_sparc.py"]), \
                patch.object(fetch_sparc, "urlopen",
                             side_effect=bad_archive) as download, \
                patch.object(fetch_sparc.time, "sleep"):
            with self.assertRaises(SystemExit) as result:
                fetch_sparc.main()
            self.assertEqual(result.exception.code, 75)
            self.assertEqual(download.call_count, 3 * fetch_sparc.DOWNLOAD_ATTEMPTS)

    def test_extract_all_and_even_subset(self):
        archive = make_archive([(f"rotmod/{name}_rotmod.dat", name)
                                for name in ("E", "C", "A", "D", "B")]
                               + [("readme.txt", "ignored")])
        with tempfile.TemporaryDirectory() as temporary:
            destination = Path(temporary)
            names = extract_rotmod(archive, destination, 3)
            self.assertEqual(names, ["A_rotmod.dat", "C_rotmod.dat", "E_rotmod.dat"])
            self.assertEqual((destination / names[1]).read_text(), "C")
            self.assertEqual(len(extract_rotmod(archive, destination)), 5)
            self.assertEqual(extract_rotmod(archive, destination, 1), ["C_rotmod.dat"])

    def test_invalid_archive_or_subset_does_not_write(self):
        cases = [
            (make_archive([("other.txt", "x")]), None),
            (make_archive([("../outside.dat", "x")]), None),
            (make_archive([("a/same.dat", "x"), ("b/same.dat", "y")]), None),
            (make_archive([("one.dat", "x")]), 0),
            (make_archive([("one.dat", "x")]), 2),
        ]
        with tempfile.TemporaryDirectory() as temporary:
            destination = Path(temporary) / "data"
            for archive, subset in cases:
                with self.subTest(subset=subset), self.assertRaises(ValueError):
                    extract_rotmod(archive, destination, subset)
                self.assertFalse(destination.exists())


if __name__ == "__main__":
    unittest.main()
