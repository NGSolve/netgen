#include "logging.hpp"
#include "python_ngcore.hpp"

using std::string;

namespace ngcore
{
  namespace
  {
    struct NanobindInternalsRegistry
    {
      std::vector<nanobind::detail::nb_internals **> pointers;
      nanobind::detail::nb_internals * value = nullptr;
    };
    NanobindInternalsRegistry & GetNanobindInternalsRegistry ()
    {
      static NanobindInternalsRegistry reg;
      return reg;
    }
  }

  void RegisterNanobindInternals (nanobind::detail::nb_internals ** p)
  {
    auto & reg = GetNanobindInternalsRegistry();
    for (auto q : reg.pointers)
      if (q == p) return;
    reg.pointers.push_back(p);
    if (reg.value)
      *p = reg.value;
  }

  void SetNanobindInternals (nanobind::detail::nb_internals * value)
  {
    auto & reg = GetNanobindInternalsRegistry();
    reg.value = value;
    for (auto p : reg.pointers)
      *p = value;
  }

  bool ngcore_have_numpy = false;
  bool parallel_pickling = false;   // collective pickling is deprecated, see Mesh.Gather

  namespace detail
  {
    // keyed by the mangled name: type_info objects are not unique across
    // shared libraries (hidden visibility, dlls)
    static std::map<std::string, PyArchiveCasters>& PyArchiveCasterRegistry()
    {
      static std::map<std::string, PyArchiveCasters> reg;
      return reg;
    }
    void SetPyArchiveCasters(const std::type_info& ti, const PyArchiveCasters& casters)
    { PyArchiveCasterRegistry()[ti.name()] = casters; }
    const PyArchiveCasters* FindPyArchiveCasters(const std::type_info& ti)
    {
      auto& reg = PyArchiveCasterRegistry();
      auto it = reg.find(ti.name());
      return it == reg.end() ? nullptr : &it->second;
    }
    const PyArchiveCasters& GetPyArchiveCasters(const std::type_info& ti)
    {
      if (auto c = FindPyArchiveCasters(ti))
        return *c;
      throw Exception("Type " + Demangle(ti.name()) +
                      " is not registered for python archiving, call RegisterPyArchiveCaster<T>()");
    }
  } // namespace detail

  py::object CastAnyToPy(const std::any& a)
  {
    return detail::GetPyArchiveCasters(a.type()).any_to_py(a);
  }

  // registered type of the object, or of its nearest registered base class
  std::any CastPyToAny(py::object& obj)
  {
    for (auto cls : obj.type().attr("__mro__"))
      {
        if (!py::type_check(cls)) continue;
        if (auto c = detail::FindPyArchiveCasters(py::type_info(cls)))
          return c->py_to_any(obj);
      }
    throw Exception("Class " + PyStr(obj.type()) +
                    " is not registered for std::any conversion, call RegisterPyArchiveCaster<T>()");
  }

  void SetFlag(Flags &flags, string s, py::object value)
  {
    if (py::isinstance<py::dict>(value))
      {
        Flags nested_flags;
        for(auto item : py::borrow<py::dict>(value))
          SetFlag(nested_flags, PyStr(item.first), py::borrow(item.second));
        flags.SetFlag(s, nested_flags);
        return;
      }
    else if (py::isinstance<py::bool_>(value))
      flags.SetFlag(s, py::cast<bool>(value));
    else if (py::isinstance<py::float_>(value))
      flags.SetFlag(s, py::cast<double>(value));
    else if (py::isinstance<py::int_>(value))
      flags.SetFlag(s, double(py::cast<int>(value)));
    else if (py::isinstance<py::str>(value))
      flags.SetFlag(s, py::cast<string>(value));
    else if (py::isinstance<py::list>(value))
      {
        auto vdl = py::borrow<py::list>(value);
        if (vdl.size() > 0)
          {
            if(py::isinstance<py::float_>(vdl[0]) || py::isinstance<py::int_>(vdl[0]))
              flags.SetFlag(s, makeCArray<double>(vdl));
            else if(py::isinstance<py::str>(vdl[0]))
              flags.SetFlag(s, makeCArray<string>(vdl));
            else
              {
                std::vector<std::any> sta;
                for (auto el : vdl)
                  {
                    auto obj = py::borrow(el);
                    sta.push_back(CastPyToAny(obj));
                  }
                flags.SetFlag(s, sta);
              }
          }
        else
          {
            Array<string> dummystr;
            Array<double> dummydbl;
            Array<std::any> dummyany;
            flags.SetFlag(s,dummystr);
            flags.SetFlag(s,dummydbl);
            flags.SetFlag(s,dummyany);
          }
      }
    else if (py::isinstance<py::tuple>(value))
      SetFlag(flags, s, py::list(value));   // same as a list
    else if (py::hasattr(value.type(), "__members__") && py::hasattr(value, "__int__"))
      flags.SetFlag(s, double(int(py::int_(value))));   // enum
    else
      {
        flags.SetFlag(s, CastPyToAny(value));
      }
  }

  Flags CreateFlagsFromKwArgs(const py::kwargs& kwargs, py::object pyclass, py::list info)
  {
    static std::shared_ptr<Logger> logger = GetLogger("Flags");
    py::dict flags_dict;

    if (kwargs.contains("flags"))
      {
        logger->warn("WARNING: using flags as kwarg is deprecated{}, use the flag arguments as kwargs instead!",
                     pyclass.is_none() ? "" : std::string(" in ") + PyStr(pyclass));
        auto addflags = py::borrow<py::dict>(kwargs["flags"]);
        for (auto item : addflags)
          flags_dict[item.first] = item.second;
      }
    py::dict special;
    if(!pyclass.is_none())
      {
        py::object flags_doc = pyclass.attr("__flags_doc__")();   // dict or list of names
        for (auto item : kwargs)
          if (!PyContains(flags_doc, item.first) &&
              !(py::cast<string>(item.first) == "flags"))
            logger->warn("WARNING: kwarg '{}' is an undocumented flags option for class {}, maybe there is a typo?",
                         py::cast<string>(item.first), PyStr(pyclass));

        if(py::hasattr(pyclass,"__special_treated_flags__"))
          special = py::borrow<py::dict>(pyclass.attr("__special_treated_flags__")());
        if (!py::isinstance<py::dict>(special))
          throw Exception("__special_treated_flags__ must return a dict");
      }
    for (auto item : kwargs)
      {
        auto name = py::cast<string>(item.first);
        if (name != "flags")
          {
            if(!special.contains(name.c_str()))
              flags_dict[name.c_str()] = item.second;
          }
      }

    Flags flags;
    for(auto item : flags_dict)
      SetFlag(flags, py::cast<string>(item.first), py::borrow(item.second));

    for (auto item : kwargs)
      {
        auto name = py::cast<string>(item.first);
        if (name != "flags")
          {
            if(special.contains(name.c_str()))
              special[name.c_str()](item.second, &flags, info);
          }
      }
    return flags;
  }

  py::dict CreateDictFromFlags(const Flags& flags)
  {
    py::dict d;
    std::string key;
    for(auto i : Range(flags.GetNFlagsFlags()))
      {
        auto& f = flags.GetFlagsFlag(i, key);
        d[key.c_str()] = CreateDictFromFlags(f);
      }
    for(auto i : Range(flags.GetNStringListFlags()))
      {
        auto strlistflag = flags.GetStringListFlag(i, key);
        py::list lst;
        for(auto& val : *strlistflag)
          lst.append(val);
        d[key.c_str()] = lst;
      }
    for(auto i : Range(flags.GetNNumListFlags()))
      {
        auto numlistflag = flags.GetNumListFlag(i, key);
        py::list lst;
        for(auto& val : *numlistflag)
          lst.append(val);
        d[key.c_str()] = lst;
      }
    for(auto i : Range(flags.GetNStringFlags()))
      {
        auto val = flags.GetStringFlag(i, key);
        d[key.c_str()] = val;
      }
    for(auto i : Range(flags.GetNNumFlags()))
      {
        auto val = flags.GetNumFlag(i, key);
        d[key.c_str()] = val;
      }
    for(auto i : Range(flags.GetNDefineFlags()))
      {
        auto val = flags.GetDefineFlag(i, key);
        d[key.c_str()] = val;
      }
    for(auto i : Range(flags.GetNAnyFlags()))
      {
        auto& a = flags.GetAnyFlag(i, key);
        d[key.c_str()] = CastAnyToPy(a);
      }
    return d;
  }

} // namespace ngcore
