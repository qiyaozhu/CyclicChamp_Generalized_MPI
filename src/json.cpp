// Implements the minimal JSON parser used for portable configuration handling. The parser produces a small
// typed value tree and precise validation errors without requiring an external JSON dependency.
#include "json.hpp"

#include <cctype>
#include <cmath>
#include <limits>

namespace cc::json {
namespace {

// Recursive-descent parsing keeps byte position in one object so every syntax error reports a useful location.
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

} // namespace

// Public accessors separate syntax parsing from schema conversion and produce field-specific type errors.
const Value* Value::find(const std::string& key) const
{
    if (!is_object()) return nullptr;
    auto it = object.find(key);
    if (it == object.end()) return nullptr;
    return &it->second;
}

Value parse(const std::string& text)
{
    return Parser(text).parse_document();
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
