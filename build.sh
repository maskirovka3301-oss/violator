#!/bin/bash

# HackRF Waterfall Build Script for macOS
# Requires: Homebrew, HackRF, FFTW3, CMake

set -e

echo "=== HackRF Waterfall Build Script for macOS ==="
echo ""

# Check for Homebrew
if ! command -v brew &> /dev/null; then
    echo "❌ Homebrew not found. Please install Homebrew first:"
    echo "   /bin/bash -c \"\$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)\""
    exit 1
fi

echo "✅ Homebrew found"

# Install dependencies
echo ""
echo "📦 Installing dependencies..."
brew install hackrf
brew install fftw
brew install cmake
brew install pkg-config
brew install freeglut

brew link freeglut

echo "✅ Dependencies installed"

# Create build directory
echo ""
echo "🔨 Creating build directory..."
mkdir -p build
cd build

# Configure with CMake
echo "📋 Configuring with CMake..."
cmake .. -DCMAKE_BUILD_TYPE=Release

# Build
echo "🏗️  Building..."
make -j$(sysctl -n hw.ncpu)

echo ""
echo "✅ Build complete!"
echo ""
echo "📍 Executable location: $(pwd)/violator"
echo ""
echo "🚀 To run:"
echo "   sudo ./violator"
echo ""
echo "⚠️  Note: You may need sudo for HackRF access, or set up udev rules."

cd ..
