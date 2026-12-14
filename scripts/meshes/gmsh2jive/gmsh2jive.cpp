// gmsh2jive: convert a GMSH mesh to a JIVE mesh. Standard C++11 only.
//
// Reads ASCII .msh files (format 2.x or 4.1). A .geo file is first meshed
// with the gmsh executable.
//
// Output:
//   <name>.mesh  nodes, elements, and a node and element group for every
//                physical group (or unnamed entity), plus the group "all"
//
// Build:  g++ -std=c++11 -O2 -o gmsh2jive gmsh2jive.cpp
// Usage:  gmsh2jive --file <name.msh|name.geo> [--meshDim 2]
//                   [--gmsh <gmsh executable>]

#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

typedef long long                                    Index;
typedef std::pair<int, int>                          DimTag;  // (dim, tag)
typedef std::map<std::string, std::vector<Index> >   Groups;

struct Element
{
  int                 type;
  std::vector<Index>  nodes;
};

struct Mesh
{
  std::map<Index, std::array<double, 3> >  nodes;      // node tag -> coords
  std::map<DimTag, std::vector<Element> >  entities;   // entity -> elements
  std::map<DimTag, std::vector<int> >      physical;   // entity -> group tags
  std::map<DimTag, std::string>            names;      // group -> name
};

// Supported element types: gmsh type -> dimension and the gmsh index of
// each JIVE node. These are all the element types that both gmsh and JIVE
// have; the orders follow the vertex coordinates of the JIVE standard
// shapes (jive/geom: StdLine, StdTriangle, StdSquare, StdTetrahedron,
// StdCube, StdWedge). gmsh names wedges "prisms".

struct ElementType
{
  int               dim;
  std::vector<int>  order;
};

const std::map<int, ElementType> ELEMENT_TYPES =
{
  {  1, { 1, { 0, 1 } } },                                    // Line2
  {  8, { 1, { 0, 2, 1 } } },                                 // Line3
  { 26, { 1, { 0, 2, 3, 1 } } },                              // Line4
  {  2, { 2, { 0, 1, 2 } } },                                 // Triangle3
  {  9, { 2, { 0, 3, 1, 4, 2, 5 } } },                        // Triangle6
  {  3, { 2, { 0, 1, 2, 3 } } },                              // Quad4
  { 16, { 2, { 0, 4, 1, 5, 2, 6, 3, 7 } } },                  // Quad8
  { 10, { 2, { 0, 4, 1, 5, 2, 6, 3, 7, 8 } } },               // Quad9
  { 39, { 2, { 0, 4, 5, 1, 6, 7, 2, 8, 9, 3, 10, 11 } } },    // Quad12
  {  4, { 3, { 0, 1, 2, 3 } } },                              // Tet4
  { 11, { 3, { 0, 4, 1, 5, 2, 6, 7, 9, 8, 3 } } },            // Tet10
  {  5, { 3, { 0, 1, 2, 3, 4, 5, 6, 7 } } },                  // Hex8
  { 17, { 3, { 0, 8, 1, 11, 2, 13, 3, 9, 10, 12,
               14, 15, 4, 16, 5, 18, 6, 19, 7, 17 } } },      // Hex20
  {  6, { 3, { 0, 1, 2, 3, 4, 5 } } },                        // Wedge6
  { 13, { 3, { 0, 6, 1, 9, 2, 7, 8, 15, 10,
               17, 11, 16, 3, 12, 4, 14, 5, 13 } } },         // Wedge18
};

// ---------------------------------------------------------------------------
// Reading .msh files
// ---------------------------------------------------------------------------

void expect ( std::istream& in, const std::string& token )
{
  std::string s;

  if ( !( in >> s ) || s != token )
  {
    throw std::runtime_error( "malformed .msh file: expected " + token );
  }
}

// Reads the nodes of one element, or skips the rest of its line if the type
// is not supported.

bool readElement ( std::istream& in, int type, Element& elem )
{
  std::map<int, ElementType>::const_iterator it = ELEMENT_TYPES.find( type );

  if ( it == ELEMENT_TYPES.end() )
  {
    std::string rest;
    std::getline( in, rest );
    return false;
  }

  elem.type = type;
  elem.nodes.resize( it->second.order.size() );

  for ( std::size_t i = 0; i < elem.nodes.size(); i++ )
  {
    in >> elem.nodes[i];
  }

  return true;
}

// Adds an element to an entity unless the entity already has an element
// with the same nodes. Duplicates occur when an element belongs to several
// physical groups: format 2 writes it once per group.

typedef std::map<DimTag, std::set< std::vector<Index> > > ElementSet;

void addElement ( Mesh& mesh, ElementSet& seen, const DimTag& entity,
                  const Element& elem )
{
  std::vector<Index> key( elem.nodes );
  std::sort( key.begin(), key.end() );

  if ( seen[entity].insert( key ).second )
  {
    mesh.entities[entity].push_back( elem );
  }
}

void readMsh ( const std::string& fname, Mesh& mesh )
{
  std::ifstream in( fname.c_str() );

  if ( !in )
  {
    throw std::runtime_error( "cannot open " + fname );
  }

  double        version = 0.0;
  std::set<int> skipped;
  ElementSet    seen;
  std::string   token;

  while ( in >> token )
  {
    const std::string section = token.substr( 1 );

    if ( token == "$MeshFormat" )
    {
      int fileType, dataSize;
      in >> version >> fileType >> dataSize;

      if ( fileType != 0 )
      {
        throw std::runtime_error( "binary .msh files are not supported" );
      }

      if ( version < 2.0 || ( version >= 3.0 && version != 4.1 ) )
      {
        throw std::runtime_error( "only .msh formats 2.x and 4.1 are "
                                  "supported" );
      }
    }
    else if ( token == "$PhysicalNames" )
    {
      int count;
      in >> count;

      for ( int i = 0; i < count; i++ )
      {
        int         dim, tag;
        std::string name;

        in >> dim >> tag;
        std::getline( in, name );   // "name", may contain spaces

        std::size_t first = name.find( '"' );
        std::size_t last  = name.rfind( '"' );

        if ( first != std::string::npos && last > first )
        {
          mesh.names[ DimTag( dim, tag ) ] =
            name.substr( first + 1, last - first - 1 );
        }
      }
    }
    else if ( token == "$Entities" && version == 4.1 )
    {
      Index count[4];
      in >> count[0] >> count[1] >> count[2] >> count[3];

      for ( int dim = 0; dim < 4; dim++ )
      {
        for ( Index i = 0; i < count[dim]; i++ )
        {
          int         tag, nphys, phys;
          double      box;
          std::string rest;

          in >> tag;

          for ( int j = 0; j < ( dim == 0 ? 3 : 6 ); j++ )
          {
            in >> box;
          }

          in >> nphys;

          for ( int j = 0; j < nphys; j++ )
          {
            in >> phys;
            mesh.physical[ DimTag( dim, tag ) ].push_back( phys );
          }

          std::getline( in, rest );   // bounding entities
        }
      }
    }
    else if ( token == "$Nodes" && version == 4.1 )
    {
      Index nblocks, n, minTag, maxTag;
      in >> nblocks >> n >> minTag >> maxTag;

      for ( Index b = 0; b < nblocks; b++ )
      {
        int   dim, tag, parametric;
        Index count;
        in >> dim >> tag >> parametric >> count;

        std::vector<Index> tags( count );

        for ( Index i = 0; i < count; i++ )
        {
          in >> tags[i];
        }

        for ( Index i = 0; i < count; i++ )
        {
          std::array<double, 3>& x = mesh.nodes[ tags[i] ];
          double                 uvw;

          in >> x[0] >> x[1] >> x[2];

          for ( int j = 0; parametric && j < dim; j++ )
          {
            in >> uvw;
          }
        }
      }
    }
    else if ( token == "$Nodes" )   // format 2
    {
      Index count, tag;
      in >> count;

      for ( Index i = 0; i < count; i++ )
      {
        in >> tag;
        std::array<double, 3>& x = mesh.nodes[tag];
        in >> x[0] >> x[1] >> x[2];
      }
    }
    else if ( token == "$Elements" && version == 4.1 )
    {
      Index nblocks, n, minTag, maxTag;
      in >> nblocks >> n >> minTag >> maxTag;

      for ( Index b = 0; b < nblocks; b++ )
      {
        int   dim, tag, type;
        Index count, id;
        in >> dim >> tag >> type >> count;

        for ( Index i = 0; i < count; i++ )
        {
          Element elem;
          in >> id;

          if ( readElement( in, type, elem ) )
          {
            addElement( mesh, seen, DimTag( dim, tag ), elem );
          }
          else
          {
            skipped.insert( type );
          }
        }
      }
    }
    else if ( token == "$Elements" )   // format 2
    {
      Index count, id;
      in >> count;

      for ( Index i = 0; i < count; i++ )
      {
        int type, ntags;
        in >> id >> type >> ntags;

        // Tag 0 is the physical group, tag 1 the elementary entity.

        std::vector<int> tags( ntags );

        for ( int j = 0; j < ntags; j++ )
        {
          in >> tags[j];
        }

        Element elem;

        if ( !readElement( in, type, elem ) )
        {
          skipped.insert( type );
          continue;
        }

        const DimTag entity( ELEMENT_TYPES.at( type ).dim,
                             ntags > 1 ? tags[1] : 0 );

        if ( ntags > 0 && tags[0] != 0 )
        {
          std::vector<int>& phys = mesh.physical[entity];

          if ( std::find( phys.begin(), phys.end(), tags[0] ) == phys.end() )
          {
            phys.push_back( tags[0] );
          }
        }

        addElement( mesh, seen, entity, elem );
      }
    }
    else if ( token[0] == '$' )   // a section that is not needed
    {
      while ( in >> token && token != "$End" + section ) {}
      continue;
    }
    else
    {
      throw std::runtime_error( "malformed .msh file near " + token );
    }

    expect( in, "$End" + section );
  }

  if ( version == 0.0 )
  {
    throw std::runtime_error( fname + " is not a .msh file" );
  }

  for ( std::set<int>::iterator it = skipped.begin(); it != skipped.end();
        ++it )
  {
    std::cerr << "Warning: skipped elements of unsupported gmsh type "
              << *it << "\n";
  }
}

// ---------------------------------------------------------------------------
// Writing JIVE files
// ---------------------------------------------------------------------------

void writeGroups ( std::ostream& out, const Groups& groups,
                   const std::string& tag, const std::string& suffix )
{
  for ( Groups::const_iterator g = groups.begin(); g != groups.end(); ++g )
  {
    out << '<' << tag << " name=" << g->first << suffix << ">\n{";

    for ( std::size_t i = 0; i < g->second.size(); i++ )
    {
      out << ( i ? "," : "" ) << g->second[i];
    }

    out << "}\n</" << tag << ">\n\n";
  }
}

void writeJive ( const Mesh& mesh, const std::string& fname, int meshDim )
{
  // Number the elements from 1, highest dimension first, and group them by
  // physical group name (or by entity, if there is none). An element is
  // added to every physical group its entity belongs to.

  std::vector<Element> elems;
  Groups               elemGroups;

  for ( std::map<DimTag, std::vector<Element> >::const_reverse_iterator
          it = mesh.entities.rbegin(); it != mesh.entities.rend(); ++it )
  {
    const DimTag&            entity = it->first;
    std::vector<std::string> names;

    if ( mesh.physical.count( entity ) )
    {
      const std::vector<int>& tags = mesh.physical.at( entity );

      for ( std::size_t j = 0; j < tags.size(); j++ )
      {
        const DimTag group( entity.first, tags[j] );

        names.push_back( mesh.names.count( group ) ? mesh.names.at( group )
                         : "physical" + std::to_string( tags[j] ) );
      }
    }

    if ( names.empty() )
    {
      names.push_back( "eGroup" + std::to_string( entity.first ) + "_"
                       + std::to_string( entity.second ) );
    }

    for ( std::size_t i = 0; i < it->second.size(); i++ )
    {
      elems.push_back( it->second[i] );

      for ( std::size_t j = 0; j < names.size(); j++ )
      {
        elemGroups[ names[j] ].push_back( elems.size() );
      }
    }
  }

  std::vector<Index>& all = elemGroups["all"];

  for ( std::size_t i = 0; i < elems.size(); i++ )
  {
    all.push_back( i + 1 );
  }

  // Each element group has a node group with the nodes of its elements.

  Groups nodeGroups;

  for ( Groups::const_iterator g = elemGroups.begin(); g != elemGroups.end();
        ++g )
  {
    std::vector<Index>& nodes = nodeGroups[g->first];

    for ( std::size_t i = 0; i < g->second.size(); i++ )
    {
      const Element& elem = elems[ g->second[i] - 1 ];
      nodes.insert( nodes.end(), elem.nodes.begin(), elem.nodes.end() );
    }

    std::sort( nodes.begin(), nodes.end() );
    nodes.erase( std::unique( nodes.begin(), nodes.end() ), nodes.end() );
  }

  // The mesh file.

  std::ofstream out( fname.c_str() );

  if ( !out )
  {
    throw std::runtime_error( "cannot write " + fname );
  }

  std::cout << " -- Writing " << fname << "\n";
  out.precision( 16 );

  out << "<Nodes>\n";

  for ( std::map<Index, std::array<double, 3> >::const_iterator it =
          mesh.nodes.begin(); it != mesh.nodes.end(); ++it )
  {
    out << it->first;

    for ( int i = 0; i < meshDim; i++ )
    {
      out << ' ' << it->second[i];
    }

    out << ";\n";
  }

  out << "</Nodes>\n\n<Elements>\n";

  for ( std::size_t i = 0; i < elems.size(); i++ )
  {
    const std::vector<int>& order = ELEMENT_TYPES.at( elems[i].type ).order;

    out << i + 1;

    for ( std::size_t j = 0; j < order.size(); j++ )
    {
      out << ' ' << elems[i].nodes[ order[j] ];
    }

    out << ";\n";
  }

  out << "</Elements>\n\n";

  writeGroups( out, nodeGroups, "NodeGroup",    "Nodes" );
  writeGroups( out, elemGroups, "ElementGroup", "Elems" );

  if ( !out )
  {
    throw std::runtime_error( "failed writing " + fname );
  }
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------

std::string shellQuote ( const std::string& s )
{
  std::string out = "'";

  for ( std::size_t i = 0; i < s.size(); i++ )
  {
    out += ( s[i] == '\'' ) ? std::string( "'\\''" ) : std::string( 1, s[i] );
  }

  return out + "'";
}

int usage ()
{
  std::cerr <<
    "Usage: gmsh2jive --file <name.msh|name.geo> [options]\n"
    "  --meshDim <n>   mesh dimension (1, 2 or 3); default 2\n"
    "  --gmsh <exe>    gmsh executable for meshing .geo files; "
    "default gmsh\n";
  return 1;
}

int main ( int argc, char** argv )
{
  std::string file;
  std::string gmsh    = "gmsh";
  int         meshDim = 2;

  try
  {
    for ( int i = 1; i < argc; i++ )
    {
      const std::string arg = argv[i];

      if      ( arg == "--file"    && i + 1 < argc )  file    = argv[++i];
      else if ( arg == "--gmsh"    && i + 1 < argc )  gmsh    = argv[++i];
      else if ( arg == "--meshDim" && i + 1 < argc )
        meshDim = std::stoi( argv[++i] );
      else return usage();
    }

    const std::size_t dot = file.rfind( '.' );
    const std::string ext = ( dot == std::string::npos ) ? ""
                                                         : file.substr( dot );
    const std::string base = file.substr( 0, dot );

    if ( ( ext != ".msh" && ext != ".geo" ) || meshDim < 1 || meshDim > 3 )
    {
      return usage();
    }

    if ( ext == ".geo" )
    {
      const std::string cmd = shellQuote( gmsh ) + " " + shellQuote( file )
        + " -" + std::to_string( meshDim ) + " -v 1 -o "
        + shellQuote( base + ".msh" );

      std::cout << " -- Meshing " << file << "\n";

      if ( std::system( cmd.c_str() ) != 0 )
      {
        throw std::runtime_error( "meshing failed: " + cmd );
      }
    }

    Mesh mesh;

    std::cout << " -- Reading " << base << ".msh\n";
    readMsh( base + ".msh", mesh );
    writeJive( mesh, base + ".mesh", meshDim );
  }
  catch ( const std::exception& ex )
  {
    std::cerr << "Error: " << ex.what() << "\n";
    return 1;
  }

  return 0;
}
