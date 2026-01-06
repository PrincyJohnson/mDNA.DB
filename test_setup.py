"""
Test script to verify installation and basic functionality
"""

import sys
from pathlib import Path

def test_imports():
    """Test that all required modules can be imported"""
    print("Testing imports...")
    try:
        import numpy
        import pandas
        import requests
        print("✓ Core dependencies imported successfully")
        return True
    except ImportError as e:
        print(f"✗ Import error: {e}")
        print("Please install dependencies: pip install -r requirements.txt")
        return False

def test_module_imports():
    """Test that methylation_analyzer modules can be imported"""
    print("\nTesting methylation_analyzer modules...")
    try:
        from methylation_analyzer.data_loader import IlluminaEPICLoader
        from methylation_analyzer.snp_finder import SNPFinder
        from methylation_analyzer.disease_analyzer import DiseaseAnalyzer
        from methylation_analyzer.main import MethylationSNPAnalyzer
        print("✓ All modules imported successfully")
        return True
    except ImportError as e:
        print(f"✗ Module import error: {e}")
        return False

def test_basic_functionality():
    """Test basic functionality without requiring data files"""
    print("\nTesting basic functionality...")
    try:
        from methylation_analyzer.data_loader import IlluminaEPICLoader
        from methylation_analyzer.snp_finder import SNPFinder
        
        # Test loader initialization
        loader = IlluminaEPICLoader()
        print("✓ Data loader initialized")
        
        # Test SNP finder initialization
        snp_finder = SNPFinder(max_distance=10000)
        print("✓ SNP finder initialized")
        
        # Test utility functions
        from methylation_analyzer.utils import format_chromosome, calculate_distance
        assert format_chromosome('chr1') == '1'
        assert format_chromosome('23') == 'X'
        assert calculate_distance(1000, 2000) == 1000
        print("✓ Utility functions working")
        
        return True
    except Exception as e:
        print(f"✗ Functionality test error: {e}")
        import traceback
        traceback.print_exc()
        return False

def test_api_connectivity():
    """Test API connectivity (optional)"""
    print("\nTesting API connectivity...")
    try:
        import requests
        response = requests.get("https://rest.ensembl.org/info/ping", timeout=5)
        if response.status_code == 200:
            print("✓ Ensembl API is accessible")
            return True
        else:
            print(f"⚠ Ensembl API returned status {response.status_code}")
            return False
    except Exception as e:
        print(f"⚠ API connectivity test failed: {e}")
        print("  (This is okay if you're offline or behind a firewall)")
        return False

def main():
    """Run all tests"""
    print("=" * 60)
    print("DNA Methylation and SNP Analysis Tool - Setup Test")
    print("=" * 60)
    
    results = []
    
    # Run tests
    results.append(("Core Dependencies", test_imports()))
    results.append(("Module Imports", test_module_imports()))
    results.append(("Basic Functionality", test_basic_functionality()))
    results.append(("API Connectivity", test_api_connectivity()))
    
    # Summary
    print("\n" + "=" * 60)
    print("Test Summary")
    print("=" * 60)
    
    all_passed = True
    for test_name, passed in results:
        status = "✓ PASS" if passed else "✗ FAIL"
        print(f"{test_name}: {status}")
        if not passed and test_name != "API Connectivity":
            all_passed = False
    
    if all_passed:
        print("\n✓ All critical tests passed! Setup is complete.")
        print("\nNext steps:")
        print("1. Prepare your methylation data file (CSV format)")
        print("2. (Optional) Download EPIC manifest from Illumina")
        print("3. Run: python -m methylation_analyzer.main -i your_data.csv -o results/")
    else:
        print("\n✗ Some tests failed. Please check the errors above.")
        sys.exit(1)

if __name__ == "__main__":
    main()



