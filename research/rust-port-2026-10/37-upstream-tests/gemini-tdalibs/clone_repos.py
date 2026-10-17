import subprocess
import os

REPOS = [
    ("ripser", "https://github.com/Ripser/ripser.git"),
    ("ripser.py", "https://github.com/scikit-tda/ripser.py.git"),
    ("CubicalRipser_3dim", "https://github.com/shizuo-kaji/CubicalRipser_3dim.git"),
    ("CubicalRipser_2dim", "https://github.com/shizuo-kaji/CubicalRipser_2dim.git"),
    ("phat", "https://github.com/blazs/phat.git"),
    ("dionysus", "https://github.com/mrzv/dionysus.git"),
    ("hera", "https://github.com/anigmetov/hera.git"),
    ("persim", "https://github.com/scikit-tda/persim.git"),
    ("rhomboidtiling", "https://github.com/geoo89/rhomboidtiling.git"),
    ("homcloud", "https://github.com/homcloud/homcloud.git"),
    ("giotto-tda", "https://github.com/giotto-ai/giotto-tda.git"),
]

clones_dir = os.path.join(os.path.dirname(__file__), "clones")
os.makedirs(clones_dir, exist_ok=True)

for name, url in REPOS:
    dest = os.path.join(clones_dir, name)
    if not os.path.exists(dest):
        print(f"Cloning {name} from {url}...")
        try:
            subprocess.run(["git", "clone", "--depth", "1", url, dest], check=True)
        except Exception as e:
            print(f"Error cloning {name}: {e}")
    else:
        print(f"{name} already exists.")
