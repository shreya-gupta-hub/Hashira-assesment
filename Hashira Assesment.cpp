#include <iostream>
#include <string>
#include <vector>
#include <sstream>
#include <cmath>
#include <unordered_map>
using namespace std;

// Convert a string number in base b to decimal integer
long long convertToDecimal(const string &num, int base) {
    long long value = 0;
    for (char c : num) {
        int digit;
        if (isdigit(c)) digit = c - '0';
        else digit = (toupper(c) - 'A') + 10; // handle hex-like digits
        value = value * base + digit;
    }
    return value;
}

// Gaussian elimination to solve Ax=0 system
vector<long long> solveVandermonde(const vector<long long> &roots, int k) {
    // Vandermonde matrix
    vector<vector<double>> A(k, vector<double>(k, 0.0));
    vector<double> b(k, 0.0);

    for (int i = 0; i < k; i++) {
        long long r = roots[i];
        double val = 1.0;
        for (int j = 0; j < k; j++) {
            A[i][j] = val;
            val *= r;
        }
        b[i] = 0.0; // homogeneous system
    }

    // Trick: Since it's homogeneous, we can fix highest coeff = 1
    // and solve reduced system
    vector<long long> coeff(k, 0);
    coeff[k-1] = 1; // fix leading coefficient

    // Back substitution using Vieta’s formula:
    // Polynomial with given roots is (x - r1)(x - r2)...(x - rk)
    vector<long long> poly = {1}; // start with "1"
    for (long long r : roots) {
        vector<long long> newPoly(poly.size() + 1, 0);
        for (size_t i = 0; i < poly.size(); i++) {
            newPoly[i] += -r * poly[i];
            newPoly[i+1] += poly[i];
        }
        poly = newPoly;
    }

    return poly; // coefficients a0...ak
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    string input, line;
    while (getline(cin, line)) {
        input += line;
    }

    // Extract n and k
    size_t posN = input.find("\"n\"");
    size_t posK = input.find("\"k\"");
    int n = stoi(input.substr(input.find(":", posN)+1));
    int k = stoi(input.substr(input.find(":", posK)+1));

    vector<long long> roots;
    size_t pos = 0;
    while ((pos = input.find("\"base\"", pos)) != string::npos) {
        size_t baseStart = input.find(":", pos)+1;
        size_t baseEnd = input.find(",", baseStart);
        int base = stoi(input.substr(baseStart, baseEnd-baseStart));

        size_t valStart = input.find("\"value\"", baseEnd);
        valStart = input.find("\"", valStart+1)+1;
        size_t valEnd = input.find("\"", valStart);
        string value = input.substr(valStart, valEnd-valStart);

        long long root = convertToDecimal(value, base);
        roots.push_back(root);

        pos = valEnd;
    }

    // Use only first k roots
    vector<long long> selectedRoots(roots.begin(), roots.begin()+k);

    vector<long long> coeff = solveVandermonde(selectedRoots, k);

    cout << "Polynomial Coefficients (a0 ... ak):\n";
    for (long long c : coeff) cout << c << " ";
    cout << "\n";

    return 0;
}