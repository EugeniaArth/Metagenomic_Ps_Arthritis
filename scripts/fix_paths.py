import re
import os

def fix_file(filepath, root_var):
    with open(filepath, "r") as f:
        content = f.read()
    
    # Pattern 1: Replace any line that sets PROJ_ROOT/PROJECT_ROOT <- getwd() or normalizePath(getwd())
    old_roots = [
        r'PROJ_ROOT\s*<-\s*getword\(\)',
        r'PROJ_ROOT\s*<-\s*normalizePath\(getwd\(\)\)',
        r'PROJECT_ROOT\s*<-\s*normalizePath\(getwd\(\)\)',
        r'#.*?Project root.*?\n.*?(?:PROJ|PROJECT)_ROOT\s*<-',
        r'^#.*?Detect project root.*?\n.*?(?:PROJ|PROJECT)_ROOT\s*<-',
        r'# Robust project root detection.*?\n_DATA_DIR\s*=.*?\nFIG_DIR.*?\ndir\.create.*?\n\n# Load precomputed',
        r'PROJ_ROOT\s*<-\s*getwd\(\).*?\nDATA_DIR.*?\nFIG_DIR.*?\ndir\.create.*?\n\nps',
    ]
    
    replacement = (
        "# Detect project root from the location of scripts/ dir, NOT getwd()\n"
        "_PROG_DIR_  <- dirname(normalizePath(\"scripts\"))\n"
        "{root_var}    <- if (file.exists(file.path(_PROG_DIR_, \"TettAJ_analysis.Rmd\"))) _PROG_DIR_ else normalizePath(getwd())\n"
        "DATA_DIR      <- file.path({root_var}, \"data\")\n"
        "FIG_DIR       <- file.path({root_var}, \"figures\")\n"
        "dir.create(FIG_DIR, recursive=TRUE, showWarnings=FALSE)\n"
    ).format(root_var=root_var)
    
    new_content = content
    
    # Try different replacements
    for pattern in old_roots:
        try:
            new_content = re.sub(pattern, replacement, new_content, flags=re.DOTALL | re.MULTILINE)
        except re.error:
            pass
    
    if new_content != content:
        with open(filepath, "w") as f:
            f.write(new_content)
        print(f"Fixed: {filepath}")
        return True
    else:
        print(f"No change: {filepath}")
        return False

for fname in ["scripts/01_load_and_clean.R", "scripts/02_alpha_beta_diversity.R", "scripts/03_differential_abundance.R"]:
    if not os.path.exists(fname):
        print(f"Missing: {fname}")
    else:
        fix_file(fname, "PROJ_ROOT" if "01" not in fname else "PROJECT_ROOT")
