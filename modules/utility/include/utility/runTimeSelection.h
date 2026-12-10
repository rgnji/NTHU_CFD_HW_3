#pragma once

#include <map>
#include <string>
#include <memory>
#include <stdexcept>
#include <utility>


#define defineTable(BaseType, argList, parList)                               \
    using tableType = std::unique_ptr<BaseType>(*) argList;                   \
                                                                              \
    static std::map<std::string, tableType>& table()                          \
    {                                                                         \
        static std::map<std::string, tableType> t;                            \
        return t;                                                             \
    }                                                                         \
                                                                              \
    template<class Derived>                                                   \
    struct Register                                                           \
    {                                                                         \
        explicit Register(const std::string& type)                            \
        {                                                                     \
            table()[type] = [] argList -> std::unique_ptr<BaseType>           \
            {                                                                 \
                return std::make_unique<Derived> parList;                     \
            };                                                                \
        }                                                                     \
    };                                                                        \
                                                                              \
    template<class... Args>                                                   \
    static std::unique_ptr<BaseType> New                                      \
        (const std::string& name, Args&&... args)                             \
    {                                                                         \
        auto it = table().find(name);                                         \
        if (it == table().end())                                              \
        {                                                                     \
            std::string valid;                                                \
            for (const auto& entry : table()) valid += " " + entry.first;     \
            throw std::runtime_error                                          \
            (                                                                 \
                "Unknown " #BaseType " type '" + name + "'. Valid types:" + valid \
            );                                                                \
        }                                                                     \
        return it->second(std::forward<Args>(args)...);                       \
    }                                                                         \
    static_assert(true, "")


#define addToTable(BaseType, Type)                                            \
    namespace                                                                 \
    {                                                                         \
        const BaseType::Register<Type> BaseType##Type##Register(#Type);       \
    }                                                                         \
    static_assert(true, "")


#define addToTemplateTable(BaseType, Type, Arg)                               \
    namespace                                                                 \
    {                                                                         \
        const BaseType<Arg>::Register<Type<Arg>>                              \
            BaseType##Type##Arg##Register(#Type);                             \
    }                                                                         \
    static_assert(true, "")


#define addToTemplateTableAll(BaseType, Type)                                 \
    addToTemplateTable(BaseType, Type, double);                               \
    addToTemplateTable(BaseType, Type, Vector)