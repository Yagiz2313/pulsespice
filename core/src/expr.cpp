#include "pulsespice/expr.hpp"
#include "pulsespice/types.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

namespace pulsespice {

std::string toLower(const std::string& s) {
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return r;
}

std::string toUpper(const std::string& s) {
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return r;
}

std::string trim(const std::string& s) {
    size_t start = 0;
    while (start < s.size() && std::isspace(static_cast<unsigned char>(s[start]))) ++start;
    size_t end = s.size();
    while (end > start && std::isspace(static_cast<unsigned char>(s[end - 1]))) --end;
    return s.substr(start, end - start);
}

namespace {

double spiceSuffixMultiplier(const std::string& suf_raw) {
    std::string suf = toLower(suf_raw);
    if (suf.empty()) return 1.0;
    if (suf == "%") return 0.01;
    if (suf.rfind("meg", 0) == 0) return 1e6;
    if (suf.rfind("mil", 0) == 0) return 25.4e-6;
    char c = suf[0];
    switch (c) {
        case 'f': return 1e-15;
        case 'p': return 1e-12;
        case 'n': return 1e-9;
        case 'u': return 1e-6;
        case 'm': return 1e-3;
        case 'k': return 1e3;
        case 'g': return 1e9;
        case 't': return 1e12;
        // Trailing units like "v", "a", "s", "hz", "ohm", "h"
        case 'v':
        case 'a':
        case 's':
        case 'h':
        case 'o':
            return 1.0;
        default:
            return std::nan("");
    }
}

class ExprParser {
public:
    ExprParser(const std::string& text,
               const std::unordered_map<std::string, double>& params)
        : s_(text), pos_(0), params_(params) {}

    double parse() {
        double v = parseAddSub();
        skipWs();
        if (pos_ != s_.size()) {
            throw std::runtime_error("Unexpected token in expression: '" + s_.substr(pos_) + "'");
        }
        return v;
    }

private:
    const std::string& s_;
    size_t pos_;
    const std::unordered_map<std::string, double>& params_;

    void skipWs() {
        while (pos_ < s_.size() && std::isspace(static_cast<unsigned char>(s_[pos_]))) ++pos_;
    }

    bool match(char c) {
        skipWs();
        if (pos_ < s_.size() && s_[pos_] == c) {
            ++pos_;
            return true;
        }
        return false;
    }

    double parseAddSub() {
        double lhs = parseMulDiv();
        while (true) {
            if (match('+')) lhs += parseMulDiv();
            else if (match('-')) lhs -= parseMulDiv();
            else break;
        }
        return lhs;
    }

    double parseMulDiv() {
        double lhs = parsePower();
        while (true) {
            if (match('*')) lhs *= parsePower();
            else if (match('/')) {
                double rhs = parsePower();
                if (rhs == 0.0) throw std::runtime_error("Division by zero in expression");
                lhs /= rhs;
            } else break;
        }
        return lhs;
    }

    double parsePower() {
        double lhs = parseUnary();
        skipWs();
        if (pos_ < s_.size() && s_[pos_] == '^') {
            ++pos_;
            double rhs = parsePower();
            return std::pow(lhs, rhs);
        }
        if (pos_ + 1 < s_.size() && s_[pos_] == '*' && s_[pos_ + 1] == '*') {
            pos_ += 2;
            double rhs = parsePower();
            return std::pow(lhs, rhs);
        }
        return lhs;
    }

    double parseUnary() {
        if (match('+')) return parseUnary();
        if (match('-')) return -parseUnary();
        return parsePrimary();
    }

    double parsePrimary() {
        skipWs();
        if (pos_ >= s_.size()) throw std::runtime_error("Unexpected end of expression");

        if (match('(')) {
            double v = parseAddSub();
            if (!match(')')) throw std::runtime_error("Missing closing ')' in expression");
            return v;
        }

        // Number with optional SPICE suffix
        if (std::isdigit(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '.') {
            const char* start = s_.c_str() + pos_;
            char* endptr = nullptr;
            double val = std::strtod(start, &endptr);
            if (endptr == start) throw std::runtime_error("Invalid numeric literal");
            pos_ = static_cast<size_t>(endptr - s_.c_str());

            size_t suf_start = pos_;
            while (pos_ < s_.size() && (std::isalpha(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '%')) {
                ++pos_;
            }
            if (pos_ > suf_start) {
                std::string suf = s_.substr(suf_start, pos_ - suf_start);
                double mult = spiceSuffixMultiplier(suf);
                if (std::isnan(mult)) {
                    throw std::runtime_error("Unknown unit suffix: '" + suf + "'");
                }
                val *= mult;
            }
            return val;
        }

        // Identifier or function
        if (std::isalpha(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '_') {
            size_t start = pos_;
            while (pos_ < s_.size() &&
                   (std::isalnum(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '_')) {
                ++pos_;
            }
            std::string ident = toLower(s_.substr(start, pos_ - start));

            if (match('(')) {
                std::vector<double> args;
                if (!match(')')) {
                    args.push_back(parseAddSub());
                    while (match(',')) {
                        args.push_back(parseAddSub());
                    }
                    if (!match(')')) throw std::runtime_error("Missing ')' in function call: " + ident);
                }
                if (ident == "sin" && args.size() == 1) return std::sin(args[0]);
                if (ident == "cos" && args.size() == 1) return std::cos(args[0]);
                if (ident == "tan" && args.size() == 1) return std::tan(args[0]);
                if (ident == "exp" && args.size() == 1) return std::exp(args[0]);
                if ((ident == "ln" || ident == "log") && args.size() == 1) return std::log(args[0]);
                if (ident == "log10" && args.size() == 1) return std::log10(args[0]);
                if (ident == "sqrt" && args.size() == 1) return std::sqrt(args[0]);
                if (ident == "abs" && args.size() == 1) return std::fabs(args[0]);
                if (ident == "pow" && args.size() == 2) return std::pow(args[0], args[1]);
                if (ident == "min" && args.size() == 2) return std::min(args[0], args[1]);
                if (ident == "max" && args.size() == 2) return std::max(args[0], args[1]);
                throw std::runtime_error("Unknown function or bad arity: " + ident);
            }

            if (ident == "pi") return kPi;
            if (ident == "e") return 2.71828182845904523536;
            auto it = params_.find(ident);
            if (it != params_.end()) return it->second;
            throw std::runtime_error("Undefined parameter: '" + ident + "'");
        }

        throw std::runtime_error("Invalid character in expression: '" + s_.substr(pos_, 1) + "'");
    }
};

} // namespace

double evalExpression(const std::string& expr,
                      const std::unordered_map<std::string, double>& params) {
    std::string cleaned = trim(expr);
    if (cleaned.size() >= 2 && cleaned.front() == '{' && cleaned.back() == '}') {
        cleaned = trim(cleaned.substr(1, cleaned.size() - 2));
    }
    ExprParser p(cleaned, params);
    return p.parse();
}

bool parseSpiceNumber(const std::string& token,
                      const std::unordered_map<std::string, double>& params,
                      double& out_value,
                      std::string* err) {
    std::string s = trim(token);
    if (s.empty()) {
        if (err) *err = "Empty value";
        return false;
    }

    // Fast path for braced expression or param reference
    if (s.front() == '{' && s.back() == '}') {
        try {
            out_value = evalExpression(s, params);
            return std::isfinite(out_value);
        } catch (const std::exception& ex) {
            if (err) *err = ex.what();
            return false;
        }
    }

    // Direct parameter match
    auto pit = params.find(toLower(s));
    if (pit != params.end()) {
        out_value = pit->second;
        return true;
    }

    // Fast numeric + SPICE suffix parse
    const char* cstr = s.c_str();
    char* endptr = nullptr;
    double val = std::strtod(cstr, &endptr);
    if (endptr != cstr) {
        std::string rest = trim(std::string(endptr));
        if (rest.empty()) {
            out_value = val;
            return std::isfinite(out_value);
        }
        double mult = spiceSuffixMultiplier(rest);
        if (!std::isnan(mult)) {
            out_value = val * mult;
            return std::isfinite(out_value);
        }
    }

    // Fallback to general expression parser
    try {
        out_value = evalExpression(s, params);
        return std::isfinite(out_value);
    } catch (const std::exception& ex) {
        if (err) *err = ex.what();
        return false;
    }
}

} // namespace pulsespice
