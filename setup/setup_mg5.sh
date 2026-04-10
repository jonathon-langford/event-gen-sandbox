#!/usr/bin/env bash
set -e

IWD=${PWD}
source env.sh

if [ -z "${LHAPDF_CONFIG_PATH}" ]; then echo "ERROR: environment variable LHAPDF_CONFIG_PATH is not set"; exit 1; fi
if [ -z "${MG_DIR}" ]; then echo "ERROR: environment variable MG_DIR is not set"; exit 1; fi
if [ -z "${MG_TARBALL}" ]; then echo "ERROR: environment variable MG_TARBALL is not set"; exit 1; fi

# Local LHAPDF installation
if [ ${LOCAL_LHAPDF} -eq 1 ]; then
  echo "ERROR: environment variable LHAPDF_CONFIG_PATH is not set" 
  wget "https://lhapdf.hepforge.org/downloads/?f=${LHAPDF_VERSION}.tar.gz" -O "${LHAPDF_VERSION}.tar.gz"
  tar xf "${LHAPDF_VERSION}.tar.gz"
  rm "${LHAPDF_VERSION}.tar.gz"
  mkdir lhapdf
  pushd "${LHAPDF_VERSION}"
	  PYTHON_VERSION=3 ./configure --prefix="${IWD}/lhapdf/"
    make
    make install
  popd
  rm -r "${LHAPDF_VERSION}"
fi

# Madgraph installation with Pythia for showering
if [ -d "${MG_DIR}" ]; then
  echo "Directory ${MG_DIR} already exists, remove this first to re-install"
  exit 1
fi

wget "https://launchpad.net/mg5amcnlo/lts/2.9.x/+download/${MG_TARBALL}"
tar -zxf "${MG_TARBALL}"
rm "${MG_TARBALL}"

# Create MG config
{
	echo "set lhapdf ${LHAPDF_CONFIG_PATH}"
	echo "set auto_update 0"
	echo "set automatic_html_opening False"
	echo "set auto_convert_model T"
	echo "save options --all"
  echo "install pythia8 --local"
} > mgconfigscript

pushd "${MG_DIR}"
  # Use the bundled installer script, not the one downloaded from the server
  tar -zxf vendor/OfflineHEPToolsInstaller.tar.gz -C ../
	./bin/mg5_aMC ../mgconfigscript
popd
