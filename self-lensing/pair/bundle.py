"""Create a private offline replay archive from downloaded caches, with SHA-256 validation."""

from pathlib import Path
import argparse
import hashlib
from zipfile import ZipFile, ZIP_DEFLATED


def bundle(dest, inputs):
    files = []
    for folder in ("chains", "pix3/raw", "uv3/raw"):
        directory = inputs / folder
        for f in sorted(directory.glob("*")):
            if not f.is_file() or f.name.startswith("."):
                continue
            files.append((f, folder + "/" + f.name))
    assert sum(x.startswith("pix3/raw") for _, x in files) == 14
    assert sum(x.startswith("chains/") for _, x in files) == 30
    verify = {k: hashlib.sha256(f.read_bytes()).hexdigest() for f, k in files}
    with ZipFile(dest, "w", ZIP_DEFLATED, compresslevel=5) as z:
        for f, k in files:
            z.write(f, k)
        z.writestr("SHA256SUMS", "".join(f"{v}  {k}\n" for k, v in verify.items()))
        z.writestr(
            "使用说明.txt",
            "请解压至 phillippro/Gaia-DR4 仓库的 self-lensing/pair 目录。\n"
            + "内含 14 个 TESS 原始 7×7 像素切片、两目标光谱与紫外档案和模型输入，以及 15 组模型各两条独立集合采样链的抽稀副本。\n"
            + "在 pair 下运行 sha256sum -c SHA256SUMS 核对内容，并参照 README.md。数据归原始档案及出版者所有。\n",
        )
    with ZipFile(dest) as z:
        assert z.testzip() is None
        assert all(
            hashlib.sha256(z.read(k)).hexdigest() == v for k, v in verify.items()
        )
    print(dest, dest.stat().st_size, len(verify))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("dest", type=Path)
    ap.add_argument("--inputs", type=Path, default=Path("."))
    a = ap.parse_args()
    bundle(a.dest, a.inputs)
