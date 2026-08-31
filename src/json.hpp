// Provides the small JSON value model and parser used for configuration loading. It deliberately supports
// only the data access needed by CyclicChamp, avoiding a runtime dependency on an external JSON library.
#pragma once

#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace cc::json {

class Error : public std::runtime_error {
public:
    explicit Error(const std::string& message) : std::runtime_error(message) {}
};

struct Value {
    enum class Type { Null, Bool, Number, String, Array, Object };

    Type type = Type::Null;
    bool boolean = false;
    double number = 0.0;
    std::string string;
    std::vector<Value> array;
    std::map<std::string, Value> object;

    bool is_null() const { return type == Type::Null; }
    bool is_bool() const { return type == Type::Bool; }
    bool is_number() const { return type == Type::Number; }
    bool is_string() const { return type == Type::String; }
    bool is_array() const { return type == Type::Array; }
    bool is_object() const { return type == Type::Object; }

    const Value* find(const std::string& key) const;
};

Value parse(const std::string& text);

std::string as_string(const Value& value, const std::string& label);
double as_number(const Value& value, const std::string& label);
int as_int(const Value& value, const std::string& label);
bool as_bool(const Value& value, const std::string& label);

} // namespace cc::json
