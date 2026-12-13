#!/usr/bin/env bash
# ============================================================
#  ARIA — Agentic Research Intelligence for -omics Analysis
#  Installer for Ubuntu / WSL2 (Windows Subsystem for Linux)
#
#  Usage (single command):
#    bash install.sh
#
#  What this script does:
#    1. Checks system requirements
#    2. Installs system dependencies (git, curl, build tools)
#    3. Installs Miniforge (conda) if not present
#    4. Creates isolated 'aria-env' conda environment
#    5. Installs Python packages and the current Textual Control Center
#    6. Runs the configuration wizard
#    7. Downloads test dataset (PBMC 3k)
#    8. Runs installation verification tests
# ============================================================

set -e

ARIA_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARIA_VERSION="$(sed -n 's/^__version__ = "\(.*\)"/\1/p' "$ARIA_DIR/aria/version.py" | head -n 1)"
ARIA_VERSION="${ARIA_VERSION:-unknown}"

RED='\033[0;31m'; GRN='\033[0;32m'; YLW='\033[0;33m'
CYN='\033[0;36m'; BLD='\033[1m';    RST='\033[0m'

info()    { echo -e "${CYN}[ARIA]${RST} $1"; }
success() { echo -e "${GRN}[  v ]${RST} $1"; }
warn()    { echo -e "${YLW}[ /! ]${RST} $1"; }
error()   { echo -e "${RED}[  x ]${RST} $1"; exit 1; }
step()    { echo -e "\n${BLD}${CYN}--- $1 ${RST}"; }

clear
echo -e "${CYN}${BLD}"
cat << 'EOF'
   ########    ########  ##     ########
  ##      ## ##      ## ###   ##      ##
  ##      ## ##      ## ###   ##      ##
  ##      ## ######### ###    ##      ##
 ########### ##      ## ###  ###########
  ##      ## ##      ## ###   ##      ##
  ##      ## ##      ## ###   ##      ##
  ##      ## ##      ## ##    ##      ##
EOF
echo -e "${RST}"
echo -e "${CYN}  Agentic Research Intelligence for -omics Analysis${RST}"
echo -e "${BLD}  Installer v${ARIA_VERSION} -- Ubuntu / WSL2${RST}"
echo ""
echo -e "  This script will install ARIA and all its dependencies."
echo -e "  Estimated time: ${BLD}10-20 minutes${RST} (depends on connection speed)"
echo ""
read -p "  Press ENTER to continue or Ctrl+C to cancel... "

# ── Step 1: System check ──────────────────────────────────────────────────────
step "Step 1/8 -- Checking system requirements"

IS_WSL=false
if grep -qi microsoft /proc/version 2>/dev/null; then
    IS_WSL=true
    success "WSL2 detected (Windows Subsystem for Linux)"
else
    success "Native Linux detected"
fi

if ! grep -qi ubuntu /etc/os-release 2>/dev/null; then
    warn "Installer tested on Ubuntu. Other distributions may work but are not guaranteed."
fi

RAM_GB=$(free -g | awk '/^Mem:/{print $2}')
info "Available RAM: ${RAM_GB}GB"
if [ "$RAM_GB" -lt 8 ]; then
    warn "Less than 8GB RAM. Core checks may run, but real analyses can fail or exhaust memory."
elif [ "$RAM_GB" -ge 16 ]; then
    success "RAM meets the general workstation recommendation"
fi

DISK_GB=$(df -BG "$HOME" | awk 'NR==2{print $4}' | tr -d 'G')
info "Free disk space: ${DISK_GB}GB"
if [ "$DISK_GB" -lt 10 ]; then
    error "At least 10GB free space required. Free up disk space and retry."
fi

if ! curl -s --max-time 5 https://pypi.org > /dev/null 2>&1; then
    error "No internet connection. ARIA requires internet access for installation."
fi
success "Internet connection OK"

# ── Step 2: System dependencies ──────────────────────────────────────────────
step "Step 2/8 -- Installing system dependencies"

info "Updating package list..."
sudo apt-get update -qq

info "Installing base tools..."
sudo apt-get install -y -qq \
    git curl wget build-essential \
    zlib1g-dev libssl-dev libbz2-dev \
    libreadline-dev libsqlite3-dev \
    libffi-dev ca-certificates 2>/dev/null

success "System dependencies installed"

# ── Step 3: Conda ─────────────────────────────────────────────────────────────
step "Step 3/8 -- Setting up Conda (environment manager)"

CONDA_CMD=""
if command -v conda &>/dev/null; then
    CONDA_CMD="conda"
    success "Conda already installed: $(conda --version)"
elif command -v mamba &>/dev/null; then
    CONDA_CMD="mamba"
    success "Mamba already installed"
else
    info "Installing Miniforge (lightweight conda, no commercial restrictions)..."
    MINIFORGE_URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
    MINIFORGE_INSTALLER="/tmp/miniforge_installer.sh"
    wget -q --show-progress "$MINIFORGE_URL" -O "$MINIFORGE_INSTALLER"
    bash "$MINIFORGE_INSTALLER" -b -p "$HOME/miniforge3"
    rm -f "$MINIFORGE_INSTALLER"
    export PATH="$HOME/miniforge3/bin:$PATH"
    echo 'export PATH="$HOME/miniforge3/bin:$PATH"' >> "$HOME/.bashrc"
    conda init bash > /dev/null 2>&1
    source "$HOME/.bashrc" 2>/dev/null || true
    CONDA_CMD="conda"
    success "Miniforge installed at ~/miniforge3"
fi

# ── Step 4: ARIA environment ──────────────────────────────────────────────────
step "Step 4/8 -- Creating isolated environment 'aria-env'"

if conda env list | grep -q "^aria-env"; then
    warn "Environment 'aria-env' already exists."
    read -p "  Recreate from scratch? (y/N): " RECREATE
    if [[ "$RECREATE" =~ ^[yY]$ ]]; then
        conda env remove -n aria-env -y
        info "Previous environment removed."
    else
        info "Using existing environment."
    fi
fi

if ! conda env list | grep -q "^aria-env"; then
    info "Creating environment with Python 3.11..."
    conda create -n aria-env python=3.11 -y -q
    success "Environment 'aria-env' created"
fi

CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate aria-env
success "Environment 'aria-env' activated"

# ── Step 5: Python packages ───────────────────────────────────────────────────
step "Step 5/8 -- Installing Python packages"

info "Installing the pinned core/orchestrator environment..."
pip install -q --requirement "$ARIA_DIR/requirements.lock"
success "Pinned core requirements installed"

info "Installing this ARIA source revision..."
pip install -q --no-deps -e "$ARIA_DIR"
success "ARIA installed from: $ARIA_DIR"

# ── Step 6: Friendly AI provider configuration (`aria init`) ──────────────────
step "Step 6/8 -- AI provider configuration (Claude, OpenAI, Gemini, Ollama, or Offline Demo)"

ARIA_CONFIG_DIR="$HOME/.aria"
mkdir -p "$ARIA_CONFIG_DIR"

if aria init --no-test; then
    success "AI configuration step complete (re-run anytime with: aria init)"
else
    warn "Skipped AI setup; you can still run 'aria demo' offline or configure later with: aria init"
fi

# ── Step 7: Test dataset ──────────────────────────────────────────────────────
step "Step 7/8 -- Downloading test dataset (PBMC 3k)"

DATA_DIR="$HOME/aria-data"
PBMC_DIR="$DATA_DIR/pbmc3k_test"
mkdir -p "$PBMC_DIR"

echo ""
echo -e "  Downloading PBMC 3k from 10x Genomics (~80MB)."
echo -e "  Standard human peripheral blood mononuclear cells dataset."
echo ""

PBMC_URL="https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
PBMC_TAR="/tmp/pbmc3k.tar.gz"

if [ -f "$PBMC_DIR/matrix.mtx.gz" ] || [ -f "$PBMC_DIR/barcodes.tsv.gz" ]; then
    success "PBMC 3k dataset already present"
else
    if wget -q --show-progress "$PBMC_URL" -O "$PBMC_TAR" 2>&1; then
        tar -xzf "$PBMC_TAR" -C "$PBMC_DIR" --strip-components=2
        rm -f "$PBMC_TAR"
        success "PBMC 3k downloaded to: $PBMC_DIR"
    else
        warn "Automatic download failed. Download manually from:"
        warn "  https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/"
        warn "Extract the archive and place files in: $PBMC_DIR"
    fi
fi

# ── Step 8: Verify ────────────────────────────────────────────────────────────
step "Step 8/8 -- Verifying installation"

echo ""
info "Running ARIA doctor smoke checks..."
echo ""

set -a
[ -f "$ARIA_CONFIG_DIR/.env" ] && source "$ARIA_CONFIG_DIR/.env"
set +a

if aria doctor --smoke; then
    echo ""
    success "Core smoke checks passed"
else
    warn "ARIA doctor reported issues -- review errors above"
fi

echo ""
echo -e "  ${BLD}Primary scientific stack (aria-rna-env):${RST}"
echo -e "  Covers Bulk RNA matrices, scRNA-seq, pseudobulk DE, ORA/GSEA, LIANA, and trajectory."
echo -e "  Additional modality stacks (chromatin, multiome, hic, raw-rna) install on demand"
echo -e "  or anytime via: ${CYN}aria setup <profile>${RST} (see ${CYN}aria setup --list${RST})."
echo ""
read -p "  Install aria-rna-env now from its exact lockfile? (Y/n): " INSTALL_RNA
if [[ ! "$INSTALL_RNA" =~ ^[nN]$ ]]; then
    if aria setup rna; then
        success "Primary scientific stack (aria-rna-env) is ready"
    else
        warn "aria setup rna did not complete -- retry anytime with: aria setup rna"
    fi
else
    info "Skipped aria-rna-env; run 'aria setup rna' whenever ready."
fi

# ── Done ──────────────────────────────────────────────────────────────────────
echo ""
echo -e "${GRN}${BLD}"
echo "  +----------------------------------------------+"
echo "  |                                              |"
echo "  |   v  ARIA installed successfully            |"
echo "  |                                              |"
echo "  +----------------------------------------------+"
echo -e "${RST}"
echo ""
echo -e "  ${BLD}To use ARIA:${RST}"
echo ""
echo -e "  ${CYN}1. Activate the environment:${RST}"
echo -e "     ${BLD}conda activate aria-env${RST}"
echo ""
echo -e "  ${CYN}2. Try a 1-minute guided demo (no API key required):${RST}"
echo -e "     ${BLD}aria demo${RST}"
echo ""
echo -e "  ${CYN}3. Open the friendly browser interface (drag & drop your files):${RST}"
echo -e "     ${BLD}aria web${RST}"
echo ""
echo -e "  ${CYN}4. Or launch the terminal Control Center / re-configure AI:${RST}"
echo -e "     ${BLD}aria${RST}   (or ${BLD}aria init${RST} to switch Claude/OpenAI/Gemini/Ollama)"
echo ""
echo -e "  ${CYN}Key paths:${RST}"
echo -e "     Config:   ${BLD}~/.aria/config.yaml${RST}"
echo -e "     API keys: ${BLD}~/.aria/.env${RST}  (private, chmod 600)"
echo -e "     Memory:   ${BLD}~/.aria/memory.db${RST}"
echo -e "     Data:     ${BLD}~/aria-data/${RST}"
echo ""
echo -e "  ${YLW}Apply .bashrc changes to current session:${RST}"
echo -e "     ${BLD}source ~/.bashrc${RST}  (Conda PATH only; API keys stay in ~/.aria/.env)"
echo ""
