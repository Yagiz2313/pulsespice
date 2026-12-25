#pragma once

#include <string>
#include <unordered_map>

namespace pulsespice {

// Case-insensitive helpers
std::string toLower(const std::string& s);
std::string toUpper(const std::string& s);
std::string trim(const std::string& s);

// Parses SPICE engineering values (e.g. "10k", "4.7uF", "2.2meg", "5%", "{R1*2}")
bool parseSpiceNumber(const std::string& token,
                      const std::unordered_map<std::string, double>& params,
                      double& out_value,
                      std::string* err = nullptr);

// Evaluates algebraic expression with parameters and standard math functions
double evalExpression(const std::string& expr,
                      const std::unordered_map<std::string, double>& params);

} // namespace pulsespice
