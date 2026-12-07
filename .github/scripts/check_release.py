"""Validate the release tag and optionally check crates.io for the version."""

import argparse
import json
import os
from pathlib import Path
import re
import tomllib
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ref", help="Full Git tag ref")
    parser.add_argument("--check-registry", action="store_true")
    args = parser.parse_args()

    with Path("Cargo.toml").open("rb") as manifest:
        package = tomllib.load(manifest)["package"]
    version = package["version"]
    if not re.fullmatch(r"refs/tags/v[^/]+", args.ref) or args.ref != f"refs/tags/v{version}":
        raise SystemExit(f"Expected refs/tags/v{version}, got {args.ref!r}")
    if not args.check_registry:
        return

    name = package["name"]
    request = Request(
        f"https://crates.io/api/v1/crates/{name}/{version}",
        headers={"User-Agent": f"{name}-release-workflow"},
    )
    try:
        with urlopen(request, timeout=20) as response:
            published = json.load(response)["version"]
    except HTTPError as error:
        if error.code != 404:
            raise
        should_publish = True
    else:
        if published["num"] != version or published["yanked"]:
            raise SystemExit(f"Registry returned an unexpected or yanked version for {name} {version}")
        print(f"{name} {version} is already published.")
        should_publish = False
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"publish={str(should_publish).lower()}", file=output)


if __name__ == "__main__":
    main()
