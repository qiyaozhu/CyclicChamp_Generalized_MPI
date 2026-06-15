// Minimal JSON parser used for portable config handling without external libs.
#include "json.hpp"

#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace cc::json {
namespace {

class Parser {
public:
    explicit Parser(const std::string& text) : text_(text) {}

    Value parse_document()
    {
        skip_ws();
        Value value = parse_value();
        skip_ws();
        if (pos_ != text_.size()) {
            fail("unexpected trailing characters");
        }
        return value;
    }

private:
    const std::string& text_;
    std::size_t pos_ = 0;

    [[noreturn]] void fail(const std::string& message) const
    {
        throw Error("JSON parse error at byte " + std::to_string(pos_) + ": " + message);
    }

    void skip_ws()
    {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) {
            ++pos_;
        }
    }

    bool consume(char c)
    {
        skip_ws();
        if (pos_ < text_.size() && text_[pos_] == c) {
            ++pos_;
            return true;
        }
        return false;
    }

    char peek()
    {
        skip_ws();
        if (pos_ >= text_.size()) {
            fail("unexpected end of input");
        }
        return text_[pos_];
    }

    Value parse_value()
    {
        char c = peek();
        if (c == 'n') return parse_literal("null", Value{});
        if (c == 't') {
            Value value;
            value.type = Value::Type::Bool;
            value.boolean = true;
            return parse_literal("true", value);
        }
        if (c == 'f') {
            Value value;
            value.type = Value::Type::Bool;
            value.boolean = false;
            return parse_literal("false", value);
        }
        if (c == '"') return parse_string();
        if (c == '[') return parse_array();
        if (c == '{') return parse_object();
        if (c == '-' || std::isdigit(static_cast<unsigned char>(c))) return parse_number();
        fail("unexpected value");
    }

    Value parse_literal(const char* literal, Value value)
    {
        std::string lit(literal);
        if (text_.compare(pos_, lit.size(), lit) != 0) {
            fail("invalid literal");
        }
        pos_ += lit.size();
        return value;
    }

    Value parse_string()
    {
        if (!consume('"')) {
            fail("expected string");
        }
        Value value;
        value.type = Value::Type::String;
        while (pos_ < text_.size()) {
            char c = text_[pos_++];
            if (c == '"') {
                return value;
            }
            if (c == '\\') {
                if (pos_ >= text_.size()) fail("unterminated escape");
                char e = text_[pos_++];
                switch (e) {
                    case '"': value.string.push_back('"'); break;
                    case '\\': value.string.push_back('\\'); break;
                    case '/': value.string.push_back('/'); break;
                    case 'b': value.string.push_back('\b'); break;
                    case 'f': value.string.push_back('\f'); break;
                    case 'n': value.string.push_back('\n'); break;
                    case 'r': value.string.push_back('\r'); break;
                    case 't': value.string.push_back('\t'); break;
                    case 'u':
                        fail("unicode escapes are not supported in config files");
                    default:
                        fail("invalid escape");
                }
            } else {
                value.string.push_back(c);
            }
        }
        fail("unterminated string");
    }

    Value parse_number()
    {
        skip_ws();
        const std::size_t start = pos_;
        if (text_[pos_] == '-') ++pos_;
        while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        if (pos_ < text_.size() && text_[pos_] == '.') {
            ++pos_;
            while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        }
        if (pos_ < text_.size() && (text_[pos_] == 'e' || text_[pos_] == 'E')) {
            ++pos_;
            if (pos_ < text_.size() && (text_[pos_] == '+' || text_[pos_] == '-')) ++pos_;
            while (pos_ < text_.size() && std::isdigit(static_cast<unsigned char>(text_[pos_]))) ++pos_;
        }
        Value value;
        value.type = Value::Type::Number;
        try {
            value.number = std::stod(text_.substr(start, pos_ - start));
        } catch (const std::exception&) {
            fail("invalid number");
        }
        return value;
    }

    Value parse_array()
    {
        if (!consume('[')) fail("expected array");
        Value value;
        value.type = Value::Type::Array;
        if (consume(']')) return value;
        while (true) {
            value.array.push_back(parse_value());
            if (consume(']')) return value;
            if (!consume(',')) fail("expected ',' or ']'");
        }
    }

    Value parse_object()
    {
        if (!consume('{')) fail("expected object");
        Value value;
        value.type = Value::Type::Object;
        if (consume('}')) return value;
        while (true) {
            Value key = parse_string();
            if (!consume(':')) fail("expected ':'");
            value.object.emplace(key.string, parse_value());
            if (consume('}')) return value;
            if (!consume(',')) fail("expected ',' or '}'");
        }
    }
};

std::string escape_string(const std::string& input)
{
    std::ostringstream out;
    out << '"';
    for (char c : input) {
        switch (c) {
            case '"': out << "\\\""; break;
            case '\\': out << "\\\\"; break;
            case '\b': out << "\\b"; break;
            case '\f': out << "\\f"; break;
            case '\n': out << "\\n"; break;
            case '\r': out << "\\r"; break;
            case '\t': out << "\\t"; break;
            default: out << c; break;
        }
    }
    out << '"';
    return out.str();
}

} // namespace

const Value* Value::find(const std::string& key) const
{
    if (!is_object()) return nullptr;
    auto it = object.find(key);
    if (it == object.end()) return nullptr;
    return &it->second;
}

const Value& Value::at(const std::string& key) const
{
    const Value* value = find(key);
    if (!value) throw Error("missing JSON key: " + key);
    return *value;
}

Value parse(const std::string& text)
{
    return Parser(text).parse_document();
}

std::string dump(const Value& value, int indent)
{
    std::ostringstream out;
    const std::string pad(static_cast<std::size_t>(indent), ' ');
    switch (value.type) {
        case Value::Type::Null:
            out << "null";
            break;
        case Value::Type::Bool:
            out << (value.boolean ? "true" : "false");
            break;
        case Value::Type::Number:
            out << std::setprecision(17) << value.number;
            break;
        case Value::Type::String:
            out << escape_string(value.string);
            break;
        case Value::Type::Array:
            out << "[";
            for (std::size_t i = 0; i < value.array.size(); ++i) {
                if (i) out << ", ";
                out << dump(value.array[i], indent);
            }
            out << "]";
            break;
        case Value::Type::Object:
            out << "{";
            if (!value.object.empty()) out << "\n";
            for (auto it = value.object.begin(); it != value.object.end(); ++it) {
                if (it != value.object.begin()) out << ",\n";
                out << pad << "  " << escape_string(it->first) << ": " << dump(it->second, indent + 2);
            }
            if (!value.object.empty()) out << "\n" << pad;
            out << "}";
            break;
    }
    return out.str();
}

std::string as_string(const Value& value, const std::string& label)
{
    if (!value.is_string()) throw Error(label + " must be a string");
    return value.string;
}

double as_number(const Value& value, const std::string& label)
{
    if (!value.is_number() || !std::isfinite(value.number)) {
        throw Error(label + " must be a finite number");
    }
    return value.number;
}

int as_int(const Value& value, const std::string& label)
{
    const double number = as_number(value, label);
    const double rounded = std::floor(number);
    if (number != rounded || number < static_cast<double>(std::numeric_limits<int>::min()) ||
        number > static_cast<double>(std::numeric_limits<int>::max())) {
        throw Error(label + " must be an integer");
    }
    return static_cast<int>(number);
}

bool as_bool(const Value& value, const std::string& label)
{
    if (!value.is_bool()) throw Error(label + " must be a boolean");
    return value.boolean;
}

} // namespace cc::json
